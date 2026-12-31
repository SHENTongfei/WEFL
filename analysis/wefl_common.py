# -*- coding: utf-8 -*-
"""
Shared data layer + publication style for the WEFL figure redraws.

Loads the data tables and computes the derived statistics used by the figure
scripts. No manuscript number is hard-coded here.

Conventions:
  * subsystem index = weighted sum of H within subsystem; T = mean of four.
  * C = 4*(prod I)^(1/4)/(sum I)^4; D = sqrt(C*T).
  * obstacle M_ij = w_j(1-H_ij)/sum_k w_k(1-H_ik), computed year by year.
  * raw CV and detrended CV use population SD (ddof=0).
  * sub-period contributions use the first and last year of each non-overlapping period, divided by four.
  * Fig. 7C shares use the net contribution share (denominator = net DeltaT).
"""
import os, math
import numpy as np
import pandas as pd
import scipy.io as sio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
MAT = os.path.join(DATA, "data_guocheng.mat")
XLSX = os.path.join(DATA, "WEFLdata.xlsx")
OUT = os.path.join(ROOT, "figures", "generated")
os.makedirs(OUT, exist_ok=True)

YEARS = list(range(2013, 2025))

# code, subsystem, short English label, unit, direction
META = [
    ("W1", "Water", "Per capita water resources",      "m3 per capita",  "+"),
    ("W2", "Water", "Per capita water use",          "m3 per capita",  "-"),
    ("W3", "Water", "Domestic water share",           "%",              "-"),
    ("W4", "Water", "Industrial water share",         "%",              "-"),
    ("W5", "Water", "Agricultural water share",      "%",              "-"),
    ("E1", "Energy", "Energy production",            "10^4 tce",       "+"),
    ("E2", "Energy", "Industrial energy consumption","10^4 tce",      "-"),
    ("E3", "Energy", "Farm machinery power",         "10^4 kW",        "-"),
    ("E4", "Energy", "New-energy generation share",  "%",              "+"),
    ("F1", "Food",  "Grain sown area",               "10^4 ha",        "+"),
    ("F2", "Food",  "Grain yield per unit area",     "kg",             "+"),
    ("F3", "Food",  "Fertilizer/pesticide use",       "10^4 t",         "-"),
    ("F4", "Food",  "Effective irrigated area",       "10^4 ha",        "+"),
    ("L1", "Land",  "Population density",             "persons/km2",    "-"),
    ("L2", "Land",  "Per capita cultivated land",    "m2 per capita",  "+"),
    ("L3", "Land",  "Green coverage rate",            "%",              "+"),
    ("L4", "Land",  "Per capita green space",        "m2 per capita",  "+"),
]
CODES = [m[0] for m in META]
SUBSYS = {"Water": [i for i, m in enumerate(META) if m[1] == "Water"],
          "Energy": [i for i, m in enumerate(META) if m[1] == "Energy"],
          "Food":   [i for i, m in enumerate(META) if m[1] == "Food"],
          "Land":   [i for i, m in enumerate(META) if m[1] == "Land"]}
IDX4 = ["Iw", "Ie", "If", "Il"]
SUB_OF = {c: m[1] for c, m in zip(CODES, META)}

# ================================================================== palette
# palette_family = manbo  (academic-paper-figure-sop §1, 曼波色系)
# 1 #1B3B6F 深蓝   2 #1768A4   3 #43A7CE 同向次级   4 #95D7BC 浅(填充/CI)
# 5 #B1D48F 浅(填充/CI)  6 #2F9E5A   7 #137741 深绿
# neutral deep gray #303B40 reserved for text / axes / zero line (not a mix).
from matplotlib.colors import LinearSegmentedColormap

palette_family = "manbo"
MANBO = ["#1B3B6F", "#1768A4", "#43A7CE", "#95D7BC", "#B1D48F", "#2F9E5A", "#137741"]
INK = "#303B40"

# semantic mapping (identical in every figure, caption and body text)
SUB_COLORS = {"Water": "#1B3B6F", "Energy": "#137741",
              "Food": "#43A7CE", "Land": "#1768A4"}
COL = dict(SUB_COLORS)
# Composite T rendered in manbo (deep green); INK stays reserved for text / axes / zero line.
COL["T"] = "#137741"
COL_IDX = {"Iw": COL["Water"], "Ie": COL["Energy"], "If": COL["Food"],
           "Il": COL["Land"], "T": COL["T"]}

# sequential heat ramp: manbo order 1 -> 7
HEAT_RAMP = LinearSegmentedColormap.from_list("manbo", MANBO)
# within-group deep -> light shades (segment fill, Fig4E)
SHADES = ["#1B3B6F", "#1768A4", "#43A7CE", "#95D7BC", "#B1D48F"]
# rank sequential: 1 deepest -> 4 lightest (Fig6E)
RANK_CMAP = LinearSegmentedColormap.from_list("manbo_rank", ["#1B3B6F", "#1768A4", "#43A7CE", "#95D7BC"])
# diverging-lite for signed matrices: deep blue (negative) -> white -> deep green (positive)
MANBO_DIVERGE = LinearSegmentedColormap.from_list(
    "manbo_div", ["#1B3B6F", "#1768A4", "#F2F6F8", "#43A7CE", "#137741"])

# ------------------------------------------------------------------ load
_m = sio.loadmat(MAT)
W = np.asarray(_m["weights"]).ravel()
H = np.asarray(_m["quantized_data"])
WD = np.asarray(_m["weighted_data"])
Iw, Ie, If, Il = WD.T
T = WD.mean(axis=1)
C = np.asarray(_m["C"]).ravel()
D = np.asarray(_m["D"]).ravel()
I = {"Iw": Iw, "Ie": Ie, "If": If, "Il": Il}
IDX_MAT = WD.copy()

# obstacle year by year
_dev = W[None, :] * (1 - H)
M = _dev / _dev.sum(axis=1, keepdims=True)
M_MEAN = M.mean(axis=0)
sub_M = pd.DataFrame({s: M[:, idx].sum(axis=1) for s, idx in SUBSYS.items()},
                     index=YEARS)
sub_M_share = sub_M.div(sub_M.sum(axis=1), axis=0)

# WEFL1 thresholds (rows 14..30, cols a..e) for the E4 sweep
_xl = pd.ExcelFile(XLSX)
_th = pd.read_excel(_xl, "WEFL1", header=None)
TH = pd.DataFrame([_th.iloc[14 + i, 0:5].astype(float).values for i in range(17)],
                  index=CODES, columns=["a", "b", "c", "d", "e"])

# ------------------------------------------------------------------ derived
def cv(x, ddof=0):
    return x.std(ddof=ddof) / x.mean()

def linfit(y):
    x = np.arange(len(y))
    b1, b0 = np.polyfit(x, y, 1)
    yhat = b1 * x + b0
    r2 = 1 - ((y - yhat) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    return r2, yhat

REB = {k: y[-1] / y[0] * 100 for k, y in I.items()}
REB["T"] = T[-1] / T[0] * 100
IQR = {k: float(np.percentile(y, 75) - np.percentile(y, 25)) for k, y in I.items()}
D_T = np.diff(T)
RANGE = IDX_MAT.max(axis=1) - IDX_MAT.min(axis=1)
CORR_DT = float(np.corrcoef(D, T)[0, 1])
SUB_D = [float(D[:4].mean()), float(D[4:8].mean()), float(D[8:].mean())]

# full-period contributions to DeltaT
CONTRIB = {k: float((y[-1] - y[0]) / 4) for k, y in I.items()}
D_T_TOTAL = float(T[-1] - T[0])
SHARE_NET = {k: v / D_T_TOTAL for k, v in CONTRIB.items()}
SHARE_ABS = {k: v / sum(abs(v) for v in CONTRIB.values()) for k, v in CONTRIB.items()}

# non-overlapping sub-period contributions (first/last year, /4)
PERIODS = [("2013-2016", 0, 4), ("2017-2020", 4, 8), ("2021-2024", 8, 12)]
PERIOD_CONTRIB = {}
for label, a, b in PERIODS:
    PERIOD_CONTRIB[label] = {k: float((y[b - 1] - y[a]) / 4) for k, y in I.items()}

# leave-one-out 2024
LOO = {}
for k, drop in zip(["Iw", "Ie", "If", "Il"], ["Iw", "Ie", "If", "Il"]):
    others = [I[c] for c in IDX4 if c != drop]
    LOO[k] = float(np.mean([o[-1] for o in others]))

CV_RAW, CV_DET, R2 = {}, {}, {}
for k, y in I.items():
    CV_RAW[k] = float(cv(y, 0))
    r2, yhat = linfit(y)
    CV_DET[k] = float((y - yhat).std(ddof=0) / y.mean())
    R2[k] = float(r2)
CV_RAW["T"] = float(cv(T, 0))
_, T_hat = linfit(T)
CV_DET["T"] = float((T - T_hat).std(ddof=0) / T.mean())
R2["T"] = float(linfit(T)[0])

# variance share Cov(I_k,T)/(4 Var(T))
VAR_T = T.var(ddof=0)
VAR_SHARE = {k: float(np.cov(y, T, ddof=0)[0, 1] / (4 * VAR_T)) for k, y in I.items()}

GROWTH = {k: np.diff(y) / y[:-1] for k, y in I.items()}

# E4 sensitivity sweep (analytic membership sweep used in Supplementary Note S9)
def e4_membership(x):
    t = TH.loc["E4"]
    a, b, c, d, e = t["a"], t["b"], t["c"], t["d"], t["e"]
    if x <= a: return 0.0
    if x <= b: return 0.3 * (x - a) / (b - a)
    if x <= c: return 0.3 + 0.3 * (x - b) / (c - b)
    if x <= d: return 0.6 + 0.2 * (x - c) / (d - c)
    if x <= e: return 0.8 + 0.2 * (x - d) / (e - d)
    return 1.0

_iE4 = CODES.index("E4")
_wE4 = W[_iE4]
_ie24 = Ie[-1]
_hE4_24 = H[-1, _iE4]
_sw_x, _sw_T, _sw_D = [], [], []
for x in np.arange(4.0, 22.001, 0.01):
    h = e4_membership(float(x))
    ie24 = _ie24 - _wE4 * _hE4_24 + _wE4 * h
    t24 = (Iw[-1] + ie24 + If[-1] + Il[-1]) / 4
    prod = Iw[-1] * ie24 * If[-1] * Il[-1]
    s = Iw[-1] + ie24 + If[-1] + Il[-1]
    c24 = 4.0 * (prod / s ** 4) ** 0.25
    d24 = math.sqrt(c24 * t24)
    _sw_x.append(float(x)); _sw_T.append(float(t24)); _sw_D.append(float(d24))
SWEEP = (np.array(_sw_x), np.array(_sw_T), np.array(_sw_D))
MAX_T_PREV = float(T[:-1].max())

# ---- Fig9 statistics: subsystem and composite index series ----
LED_I = {"Iw": Iw, "Ie": Ie, "If": If, "Il": Il, "T": T}
CV_RAW_L, CV_DET_L, R2_L = CV_RAW, CV_DET, R2
VAR_SHARE_L = VAR_SHARE
GROWTH_L = GROWTH
LOO_L = LOO
MAX_T_PREV_L = MAX_T_PREV
SWEEP_L = SWEEP

# ------------------------------------------------------------------ style
def apply_style():
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.titlepad": 12,
        "axes.titlelocation": "left",
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "#E6E6E6",
        "grid.linewidth": 0.6,
        "axes.axisbelow": True,
        "figure.dpi": 150,
    })

# reusable boxplot styling (neutral ink)
BOX_MED = dict(color=INK, linewidth=1.1)
BOX_WHISK = dict(color=INK, linewidth=0.9)
BOX_CAP = dict(color=INK, linewidth=0.9)
BOX_ALPHA = 0.35  # manbo semantic fill at 35%

def panel_title(ax, letter, title):
    """Bold uppercase panel letter in the left margin, independent of the
    left-aligned axes title, so the two never touch or overlap. The letter is
    pushed well outside the axes (x=-0.26) to survive narrow axes whose
    below-legend makes the letter's fractional width grow."""
    ax.text(-0.26, 1.04, f"({letter})", transform=ax.transAxes,
            fontsize=11, fontweight="bold", va="bottom", ha="left")
    ax.set_title(title, loc="left", pad=12, fontsize=10)

def legend_below(ax, ncol=4, bbox=(0.5, -0.18), fontsize=7, loc="upper center"):
    """Place legend outside the axes, beneath it."""
    ax.legend(loc=loc, ncol=ncol, fontsize=fontsize, frameon=False,
              bbox_to_anchor=bbox)

def save(fig, name):
    """Save PNG (300 dpi) + vector PDF."""
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(OUT, name + ".pdf"), bbox_inches="tight")
    plt.close(fig)
