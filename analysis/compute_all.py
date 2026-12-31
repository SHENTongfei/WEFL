# -*- coding: utf-8 -*-
"""
compute_all.py — Full-precision analysis for the WEFL Qingdao manuscript.
Reads the raw series from data/WEFLdata.xlsx and computes the analysis chain.

Calibers:
  * 17 indicators x 12 years (2013-2024); entropy weights normalised within each
    subsystem.
  * Main chain: F3 (fertilizer/pesticide) enters SMI-P as an integer 10^4 t series
    30,29,29,29,28,28,27,27,25,25,25,24; thresholds calibrated on that series.
  * T = mean(Iw,Ie,If,Il); C = 4*(prod I / sum I^4)^0.25; D = sqrt(C*T).
  * Obstacle M_ij = w_j(1-H_ij)/sum_k w_k(1-H_ik), computed year by year, then
    averaged over the 12 years.
  * CV / detrended CV use population sd (ddof=0); variance share = Cov(I_k,T)/(4 Var(T)).
  * Variant A: F3 unrounded decimal series, food-block thresholds recalibrated on
    that series; other blocks keep main-chain H.
Output: full_precision.json next to this script.
"""
import os, json, math, time
import numpy as np
import pandas as pd
import scipy.io as sio

t0 = time.perf_counter()

# ----------------------------------------------------------------------------
# paths
# ----------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
XLSX = os.path.join(DATA, "WEFLdata.xlsx")
MAT = os.path.join(DATA, "data_guocheng.mat")
OUT_DIR = os.path.join(ROOT, "results")

YEARS = list(range(2013, 2025))
CODES = ["W1", "W2", "W3", "W4", "W5", "E1", "E2", "E3", "E4",
         "F1", "F2", "F3", "F4", "L1", "L2", "L3", "L4"]
SUBSYS = {"W": [0, 1, 2, 3, 4], "E": [5, 6, 7, 8],
          "F": [9, 10, 11, 12], "L": [13, 14, 15, 16]}
SUB_OF = {j: s for s, ix in SUBSYS.items() for j in ix}
DIRECTION = [+1, -1, -1, -1, -1, +1, -1, -1, +1,
             +1, +1, -1, +1, -1, +1, +1, +1]
N = 12

# ----------------------------------------------------------------------------
# load raw xlsx
# ----------------------------------------------------------------------------
xl = pd.ExcelFile(XLSX)
wefl = pd.read_excel(xl, "WEFL", header=None)
wefl1 = pd.read_excel(xl, "WEFL1", header=None)

raw_dec = wefl.iloc[1:13, 1:18].astype(float).to_numpy()          # 12 x 17 decimal
stored_H = wefl.iloc[15:27, 1:18].astype(float).to_numpy()
stored_w = wefl.iloc[13, 1:18].astype(float).to_numpy()
idx = wefl.iloc[28:40, :].apply(pd.to_numeric, errors="coerce")
stored_I = {s: idx.iloc[0:12, 1 + i].to_numpy() for i, s in enumerate(["W", "E", "F", "L"])}
stored_T = idx.iloc[0:12, 5].to_numpy()
stored_D = idx.iloc[0:12, 7].to_numpy()
stored_C = idx.iloc[0:12, 9].to_numpy()
stored_th = wefl1.iloc[14:31, 0:5].astype(float).to_numpy()

# E4 imputation already embedded in the published raw series (2016 interpolation,
# 2024 carry-forward 2023); keep them as-is.
assert abs(raw_dec[3, 8] - 0.5 * (raw_dec[2, 8] + raw_dec[4, 8])) < 1e-9
assert abs(raw_dec[11, 8] - raw_dec[10, 8]) < 1e-9

# ----------------------------------------------------------------------------
# main chain: F3 integer-rounded
# ----------------------------------------------------------------------------
raw_main = raw_dec.copy()
raw_main[:, 11] = np.round(raw_dec[:, 11]).astype(float)


def calibrate(x, direction):
    mu, mn, mx = float(np.mean(x)), float(np.min(x)), float(np.max(x))
    if direction == +1:
        a, e = mn * 0.92, mx * 1.08
    else:
        a, e = mx * 1.08, mn * 0.92
    b, d = (a + mu) / 2.0, (mu + e) / 2.0
    return np.array([a, b, mu, d, e])


th_main = np.array([calibrate(raw_main[:, j], DIRECTION[j]) for j in range(17)])
th_dec = np.array([calibrate(raw_dec[:, j], DIRECTION[j]) for j in range(17)])


def H_pos(x, a, b, c, d, e):
    if x <= a: return 0.0
    if x <= b: return 0.3 * (x - a) / (b - a)
    if x <= c: return 0.3 + 0.3 * (x - b) / (c - b)
    if x <= d: return 0.6 + 0.2 * (x - c) / (d - c)
    if x <= e: return 0.8 + 0.2 * (x - d) / (e - d)
    return 1.0


def H_neg(x, a, b, c, d, e):
    if x <= e: return 1.0
    if x <= d: return 0.8 + 0.2 * (d - x) / (d - e)
    if x <= c: return 0.6 + 0.2 * (c - x) / (c - d)
    if x <= b: return 0.3 + 0.3 * (b - x) / (b - c)
    if x <= a: return 0.3 * (a - x) / (a - b)
    return 0.0


def compute_H(xmat, th):
    H = np.zeros_like(xmat)
    for j in range(17):
        a, b, c, d, e = th[j]
        for i in range(N):
            H[i, j] = H_pos(xmat[i, j], a, b, c, d, e) if DIRECTION[j] == +1 \
                else H_neg(xmat[i, j], a, b, c, d, e)
    return H


H_main = compute_H(raw_main, th_main)
H_dec = compute_H(raw_dec, th_dec)


def entropy_weights(H):
    colsum = H.sum(axis=0)
    P = np.where(colsum > 0, H / colsum, 0.0)
    k = 1.0 / math.log(N)
    ent = -k * np.where(P > 0, P * np.log(P), 0.0).sum(axis=0)
    d = 1.0 - ent
    w = np.zeros(17)
    for s, ix in SUBSYS.items():
        w[ix] = d[ix] / d[ix].sum()
    return w, ent, d, P


w_main, e_main, d_main, P_main = entropy_weights(H_main)
w_dec, e_dec, d_dec, P_dec = entropy_weights(H_dec)


def aggregate(H, w):
    I = {s: H[:, ix] @ w[ix] for s, ix in SUBSYS.items()}
    T = np.mean([I["W"], I["E"], I["F"], I["L"]], axis=0)
    prod = I["W"] * I["E"] * I["F"] * I["L"]
    s = I["W"] + I["E"] + I["F"] + I["L"]
    C = 4.0 * (prod / s ** 4) ** 0.25
    D = np.sqrt(C * T)
    return I, T, C, D


I_main, T_main, C_main, D_main = aggregate(H_main, w_main)
I_dec, T_dec, C_dec, D_dec = aggregate(H_dec, w_dec)

# ----------------------------------------------------------------------------
# obstacle degree, year by year
# ----------------------------------------------------------------------------
def obstacle(H, w):
    dev = w[None, :] * (1.0 - H)
    return dev / dev.sum(axis=1, keepdims=True)


M_main = obstacle(H_main, w_main)
M_mean = M_main.mean(axis=0)
order = np.argsort(-M_mean)
rank_codes = [CODES[j] for j in order]
top4 = order[:4]
top4_share = float(M_mean[top4].sum())

sub_M = {s: M_main[:, ix].sum(axis=1) for s, ix in SUBSYS.items()}
share_mat = np.column_stack([sub_M[s] for s in ["W", "E", "F", "L"]])
share_mat = share_mat / share_mat.sum(axis=1, keepdims=True)

# ----------------------------------------------------------------------------
# decomposition
# ----------------------------------------------------------------------------
dI = {s: float(I_main[s][-1] - I_main[s][0]) for s in ["W", "E", "F", "L"]}
contrib = {s: dI[s] / 4.0 for s in dI}
dT_total = float(T_main[-1] - T_main[0])
net_share = {s: contrib[s] / dT_total for s in contrib}
abs_sum = sum(abs(v) for v in contrib.values())
abs_share = {s: contrib[s] / abs_sum for s in contrib}

periods_non = [("2013-2016", 0, 3), ("2017-2020", 4, 7), ("2021-2024", 8, 11)]
period_contrib = {}
for label, i0, i1 in periods_non:
    period_contrib[label] = {s: float((I_main[s][i1] - I_main[s][i0]) / 4.0)
                              for s in ["W", "E", "F", "L"]}

annual_dT = np.diff(T_main)
annual_dI = {s: np.diff(I_main[s]) for s in ["W", "E", "F", "L"]}

# ----------------------------------------------------------------------------
# robustness
# ----------------------------------------------------------------------------
series = {"W": I_main["W"], "E": I_main["E"], "F": I_main["F"],
          "L": I_main["L"], "T": T_main}


def linfit(y):
    x = np.arange(N)
    b1, b0 = np.polyfit(x, y, 1)
    yhat = b1 * x + b0
    r2 = 1 - ((y - yhat) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    return r2, yhat


cv_raw, cv_det, r2 = {}, {}, {}
resid = {}
for k, v in series.items():
    r2[k], yhat = linfit(v)
    resid[k] = v - yhat
    cv_raw[k] = float(v.std(ddof=0) / v.mean())
    cv_det[k] = float(resid[k].std(ddof=0) / v.mean())

loo = {}
for drop in ["W", "E", "F", "L"]:
    keep = [s for s in ["W", "E", "F", "L"] if s != drop]
    loo[drop] = float(np.mean([I_main[s][-1] for s in keep]))

var_T = float(T_main.var(ddof=0))
var_share = {s: float(np.cov(I_main[s], T_main, ddof=0)[0, 1] / (4 * var_T))
             for s in ["W", "E", "F", "L"]}
corr_DT = float(np.corrcoef(D_main, T_main)[0, 1])
rebased = {k: float(v[-1] / v[0] * 100) for k, v in series.items()}
iqr = {k: float(np.percentile(v, 75) - np.percentile(v, 25)) for k, v in series.items()}
rng = {k: float(v.max() - v.min()) for k, v in series.items()}
cum_growth = {k: float(v[-1] / v[0] - 1) for k, v in series.items()}
cagr = {k: float((v[-1] / v[0]) ** (1 / 11) - 1) for k, v in series.items()}
D_period_means = {lab: float(D_main[a:b + 1].mean()) for lab, a, b in periods_non}

# yearly ranks
ranks = np.array([[s for s, _ in sorted(
    zip(["W", "E", "F", "L"], [I_main[s][i] for s in ["W", "E", "F", "L"]]),
    key=lambda kv: -kv[1])] for i in range(N)])

# ----------------------------------------------------------------------------
# E4 sensitivity sweep
# ----------------------------------------------------------------------------
_iE4 = 8
_wE4 = w_main[_iE4]
_hE4_base = H_main[-1, _iE4]
_Ie_base = I_main["E"][-1]
_iw, _if, _il = I_main["W"][-1], I_main["F"][-1], I_main["L"][-1]
th_e4 = th_main[_iE4]


def e4_membership(x):
    a, b, c, d, e = th_e4
    if x <= a: return 0.0
    if x <= b: return 0.3 * (x - a) / (b - a)
    if x <= c: return 0.3 + 0.3 * (x - b) / (c - b)
    if x <= d: return 0.6 + 0.2 * (x - c) / (d - c)
    if x <= e: return 0.8 + 0.2 * (x - d) / (e - d)
    return 1.0


def e4_inverse(h):
    a, b, c, d, e = th_e4
    if h <= 0.3: return a + (h / 0.3) * (b - a)
    if h <= 0.6: return b + ((h - 0.3) / 0.3) * (c - b)
    if h <= 0.8: return c + ((h - 0.6) / 0.2) * (d - c)
    return d + ((h - 0.8) / 0.2) * (e - d)


def sweep_point(x):
    h = e4_membership(x)
    ie24 = _Ie_base - _wE4 * _hE4_base + _wE4 * h
    t24 = (_iw + ie24 + _if + _il) / 4.0
    prod = _iw * ie24 * _if * _il
    s = _iw + ie24 + _if + _il
    c24 = 4.0 * (prod / s ** 4) ** 0.25
    d24 = math.sqrt(c24 * t24)
    return t24, d24


max_T_prev = float(T_main[:11].max())
h_star = (4 * max_T_prev - _iw - _if - _il - _Ie_base + _wE4 * _hE4_base) / _wE4
h_star = min(max(h_star, 0.0), 1.0)
e4_T_analytic = float(e4_inverse(h_star))


def D_of_x(x): return sweep_point(x)[1]
lo, hi = 4.0, 22.0
for _ in range(100):
    mid = (lo + hi) / 2
    if D_of_x(mid) < 0.80: lo = mid
    else: hi = mid
e4_D_analytic = float((lo + hi) / 2)

grid01 = np.arange(4.0, 22.0001, 0.01)
T_scan = np.array([sweep_point(x)[0] for x in grid01])
D_scan = np.array([sweep_point(x)[1] for x in grid01])
idx_T = np.where(T_scan > max_T_prev)[0]
idx_D = np.where(D_scan >= 0.80)[0]
e4_T_grid01 = float(grid01[idx_T[0]]) if len(idx_T) else None
e4_D_grid01 = float(grid01[idx_D[0]]) if len(idx_D) else None

grid1 = np.arange(4.0, 22.0001, 0.1)
T_scan1 = np.array([sweep_point(x)[0] for x in grid1])
D_scan1 = np.array([sweep_point(x)[1] for x in grid1])
iT1 = np.where(T_scan1 > max_T_prev)[0]
iD1 = np.where(D_scan1 >= 0.80)[0]
e4_T_grid1 = float(grid1[iT1[0]]) if len(iT1) else None
e4_D_grid1 = float(grid1[iD1[0]]) if len(iD1) else None

sweep_check = {}
for x in [4.6, 7.2, 11.5, 16.7, 17.49, 19.44, 20.2]:
    t, d = sweep_point(x)
    sweep_check[str(x)] = dict(T=round(float(t), 4), D=round(float(d), 4))

# ----------------------------------------------------------------------------
# Variant A: unrounded F3, food block recalibrated on decimal F3
# ----------------------------------------------------------------------------
FOOD = [9, 10, 11, 12]
th_f3_dec = calibrate(raw_dec[:, 11], DIRECTION[11])
H_f3_dec = np.array([H_neg(raw_dec[i, 11], *th_f3_dec) for i in range(N)])
H_A = H_main.copy()
H_A[:, 11] = H_f3_dec


def food_entropy(Hf):
    colsum = Hf.sum(axis=0)
    P = np.where(colsum > 0, Hf / colsum, 1e-12)
    k = 1.0 / math.log(N)
    ent = -k * (P * np.where(P > 0, np.log(P), 0.0)).sum(axis=0)
    dd = 1.0 - ent
    return dd / dd.sum(), ent


w_A_food, e_A_food = food_entropy(H_A[:, FOOD])
If_A = H_A[:, FOOD] @ w_A_food
T_A = (I_main["W"] + I_main["E"] + If_A + I_main["L"]) / 4.0
If_A_maxdiff = float(np.max(np.abs(If_A - I_main["F"])))
T_A_maxdiff = float(np.max(np.abs(T_A - T_main)))

# Variant B: main-chain thresholds retained, decimal food values fed through
H_B = H_main.copy()
for j in FOOD:
    H_B[:, j] = np.array(
        [H_pos(raw_dec[i, j], *th_main[j]) if DIRECTION[j] == +1
         else H_neg(raw_dec[i, j], *th_main[j]) for i in range(N)])
w_B_food, _ = food_entropy(H_B[:, FOOD])
If_B = H_B[:, FOOD] @ w_B_food
T_B = (I_main["W"] + I_main["E"] + If_B + I_main["L"]) / 4.0

# ----------------------------------------------------------------------------
# cross-checks vs stored xlsx / mat targets
# ----------------------------------------------------------------------------
def maxabs(a, b): return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))

m = sio.loadmat(MAT)
mat_H = np.asarray(m["quantized_data"])
mat_w = np.asarray(m["weights"]).ravel()
mat_C = np.asarray(m["C"]).ravel()
mat_D = np.asarray(m["D"]).ravel()

crosscheck = dict(
    H_main_vs_xlsxH=maxabs(H_main, stored_H),
    H_main_vs_matH=maxabs(H_main, mat_H),
    H_dec_vs_xlsxH=maxabs(H_dec, stored_H),
    w_main_vs_xlsxw=maxabs(w_main, stored_w),
    w_main_vs_matw=maxabs(w_main, mat_w),
    th_main_vs_stored=maxabs(th_main, stored_th),
    th_dec_vs_stored=maxabs(th_dec, stored_th),
    IW_vs_stored=maxabs(I_main["W"], stored_I["W"]),
    IE_vs_stored=maxabs(I_main["E"], stored_I["E"]),
    IF_vs_stored=maxabs(I_main["F"], stored_I["F"]),
    IL_vs_stored=maxabs(I_main["L"], stored_I["L"]),
    T_vs_stored=maxabs(T_main, stored_T),
    C_vs_mat=maxabs(C_main, mat_C),
    D_vs_stored=maxabs(D_main, stored_D),
)

# ----------------------------------------------------------------------------
# assemble JSON
# ----------------------------------------------------------------------------
def arr(x): return np.round(np.asarray(x), 10).tolist()

results = dict(
    meta=dict(years=YEARS, codes=CODES,
              subsys={s: [CODES[j] for j in ix] for s, ix in SUBSYS.items()},
              direction=[("+" if d == +1 else "-") for d in DIRECTION],
              main_chain="F3 in whole 10^4 t units; thresholds calibrated on that series",
              note="Primary results use the raw indicator series; stored arrays serve as cross-checks."),
    raw=dict(decimal=arr(raw_dec), main_chain=arr(raw_main)),
    thresholds=dict(main_chain=arr(th_main), decimal_chain=arr(th_dec),
                    stored_xlsx=arr(stored_th)),
    H=dict(main_chain=arr(H_main), decimal_chain=arr(H_dec),
           stored_xlsx=arr(stored_H)),
    weights=dict(
        main_chain=arr(w_main), entropy_e=arr(e_main), deviation_d=arr(d_main),
        decimal_chain=arr(w_dec), stored_xlsx=arr(stored_w)),
    indices=dict(
        Iw=arr(I_main["W"]), Ie=arr(I_main["E"]), If=arr(I_main["F"]),
        Il=arr(I_main["L"]), T=arr(T_main), C=arr(C_main), D=arr(D_main),
        decimal_chain=dict(Iw=arr(I_dec["W"]), Ie=arr(I_dec["E"]),
                           If=arr(I_dec["F"]), Il=arr(I_dec["L"]), T=arr(T_dec))),
    stored_chain=dict(
        Iw=arr(stored_I["W"]), Ie=arr(stored_I["E"]), If=arr(stored_I["F"]),
        Il=arr(stored_I["L"]), T=arr(stored_T), C=arr(mat_C), D=arr(stored_D),
        H=arr(stored_H), weights=arr(stored_w)),
    obstacle=dict(
        M_year=arr(M_main), M_mean=arr(M_mean), mean_ranking=rank_codes,
        top4_codes=[CODES[j] for j in top4],
        top4_values=[float(M_mean[j]) for j in top4],
        top4_share=top4_share,
        subsystem_share=dict(W=arr(share_mat[:, 0]), E=arr(share_mat[:, 1]),
                             F=arr(share_mat[:, 2]), L=arr(share_mat[:, 3])),
        top6_2013=[CODES[j] for j in np.argsort(-M_main[0])[:6]],
        top6_2024=[CODES[j] for j in np.argsort(-M_main[-1])[:6]],
        E4_2013=float(M_main[0, 8]), E4_2024=float(M_main[-1, 8]),
        L2_2013=float(M_main[0, 14]), L2_2024=float(M_main[-1, 14])),
    decomposition=dict(
        dI=dI, contribution=contrib, dT_total=dT_total,
        net_share=net_share, abs_share=abs_share, abs_sum=abs_sum,
        period_nonoverlap=period_contrib,
        annual_dT=arr(annual_dT), annual_dI={s: arr(v) for s, v in annual_dI.items()},
        T_noL_2024=float(np.mean([I_main["W"][-1], I_main["E"][-1], I_main["F"][-1]]))),
    robustness=dict(
        cv_raw=cv_raw, cv_detrended_ddof0=cv_det, r2=r2,
        loo_2024=loo, loo_range=[min(loo.values()), max(loo.values())],
        variance_share=var_share, corr_DT=corr_DT,
        rebased_2013_100=rebased, iqr=iqr, range=rng,
        cumulative_growth=cum_growth, cagr=cagr,
        D_period_means=D_period_means, ranks=ranks.tolist()),
    e4_sweep=dict(
        baseline=float(raw_dec[11, 8]), max_T_prev=max_T_prev,
        T_threshold=dict(analytic=e4_T_analytic, grid_0p01=e4_T_grid01,
                        grid_0p1=e4_T_grid1),
        D_threshold=dict(analytic=e4_D_analytic, grid_0p01=e4_D_grid01,
                         grid_0p1=e4_D_grid1),
        check=sweep_check),
    variant_A=dict(
        food_weights={c: float(w) for c, w in zip(["F1", "F2", "F3", "F4"], w_A_food)},
        If=arr(If_A), T=arr(T_A),
        If_maxdiff_vs_main=If_A_maxdiff, T_maxdiff_vs_main=T_A_maxdiff,
        food_weights_B={c: float(w) for c, w in zip(["F1", "F2", "F3", "F4"], w_B_food)},
        If_maxdiff_B=float(np.max(np.abs(If_B - I_main["F"]))),
        T_maxdiff_B=float(np.max(np.abs(T_B - T_main)))),
    crosscheck=crosscheck,
)

with open(os.path.join(OUT_DIR, "full_precision.json"), "w", encoding="utf-8") as f:
    json.dump(results, f, ensure_ascii=False, indent=1, default=float)

# console audit
print("crosscheck (max abs diff vs stored targets):")
for k, v in crosscheck.items():
    print(f"  {k:24s} {v:.3e}")
print("\nindices main chain:")
for i, y in enumerate(YEARS):
    print(f"  {y} W={I_main['W'][i]:.4f} E={I_main['E'][i]:.4f} F={I_main['F'][i]:.4f} "
          f"L={I_main['L'][i]:.4f} T={T_main[i]:.4f} C={C_main[i]:.4f} D={D_main[i]:.4f}")
print("\nweights:", {c: round(float(w), 4) for c, w in zip(CODES, w_main)})
print("M_mean top:", [(rank_codes[i], round(float(M_mean[order[i]]), 4)) for i in range(6)])
print("top4 share:", round(top4_share, 4))
print("contrib:", {k: round(v, 4) for k, v in contrib.items()}, "dT=", round(dT_total, 4))
print("net share:", {k: round(v, 4) for k, v in net_share.items()})
print("abs share:", {k: round(v, 4) for k, v in abs_share.items()})
print("cv raw:", {k: round(v, 4) for k, v in cv_raw.items()})
print("cv det:", {k: round(v, 4) for k, v in cv_det.items()})
print("r2:", {k: round(v, 4) for k, v in r2.items()})
print("loo:", {k: round(v, 4) for k, v in loo.items()})
print("var share:", {k: round(v, 4) for k, v in var_share.items()})
print("corr D-T:", round(corr_DT, 5))
print("rebased:", {k: round(v, 1) for k, v in rebased.items()})
print("E4 sweep: T analytic", round(e4_T_analytic, 4), "grid.01", e4_T_grid01,
      "| D analytic", round(e4_D_analytic, 4), "grid.01", e4_D_grid01)
print("Variant A food weights:", {k: round(v, 4) for k, v in results["variant_A"]["food_weights"].items()})
print("Variant A If maxdiff", round(If_A_maxdiff, 4), "T maxdiff", round(T_A_maxdiff, 4))
print("period non:", {k: {s: round(v, 4) for s, v in d.items()} for k, d in period_contrib.items()})
print("elapsed sec:", round(time.perf_counter() - t0, 3))
print("saved full_precision.json ->", OUT_DIR)
