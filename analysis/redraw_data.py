# -*- coding: utf-8 -*-
# palette_family = manbo  (see wefl_common.py; academic-paper-figure-sop §1)
"""
Redraw data-driven figures Fig4-Fig9 to publication grade (300 dpi PNG + PDF).
All series are computed from mat/xlsx via wefl_common; no manuscript number is
hard-coded. Run:  C:/ProgramData/anaconda3/python.exe redraw_data.py

"""
import numpy as np
import matplotlib.pyplot as plt
from wefl_common import *  # noqa

apply_style()

SUB_ORDER = ["Water", "Energy", "Food", "Land"]
KEY4 = ["Iw", "Ie", "If", "Il"]
LAB4 = ["Water", "Energy", "Food", "Land"]

# manual label offsets (points) to de-clutter scatter annotations
_SCAT_OFF = {
    "W1": (5, 4), "W2": (-4, -11), "W3": (5, 3), "W4": (5, 7), "W5": (5, -9),
    "E1": (-16, 5), "E2": (5, 4), "E3": (-16, -5), "E4": (7, 3),
    "F1": (5, -7), "F2": (5, 3), "F3": (-16, 3), "F4": (5, -7),
    "L1": (-16, 7), "L2": (5, 4), "L3": (5, -9), "L4": (18, 2),
}

# ================================================================ Fig4
def fig4():
    fig, ax = plt.subplots(2, 3, figsize=(7.09, 5.6))
    ax = ax.ravel()

    # A: H heatmap
    im = ax[0].imshow(H.T, aspect="auto", cmap=HEAT_RAMP, vmin=0, vmax=1)
    ax[0].set_xticks(range(12)); ax[0].set_xticklabels(YEARS, rotation=45, ha="right", fontsize=6)
    ax[0].set_yticks(range(17)); ax[0].set_yticklabels(CODES, fontsize=6)
    panel_title(ax[0], "A", "Quantified indicator values H")

    # B: entropy weights (subsystem semantic color)
    colors = [COL[SUB_OF[c]] for c in CODES]
    ax[1].bar(CODES, W, color=colors, width=0.7)
    ax[1].set_ylabel("Entropy weight")
    ax[1].tick_params(axis="x", rotation=45, labelsize=5.5)
    for lbl in ax[1].get_xticklabels(): lbl.set_ha("right")
    panel_title(ax[1], "B", "Entropy weights")

    # C: correlation matrix
    R = np.corrcoef(H.T)
    ax[2].imshow(R, cmap=MANBO_DIVERGE, vmin=-1, vmax=1)
    ax[2].set_xticks(range(17)); ax[2].set_xticklabels(CODES, rotation=45, ha="right", fontsize=5)
    ax[2].set_yticks(range(17)); ax[2].set_yticklabels(CODES, fontsize=5)
    panel_title(ax[2], "C", "Correlation matrix")

    # D: weight vs CV of H (subsystem color, iterative repel labels + leaders)
    Hcv = np.array([H[:, j].std(ddof=0) / H[:, j].mean() for j in range(17)])
    ax[3].scatter(W, Hcv, c=colors, s=14, zorder=3)
    D_OFF = {
        "W1": (-10, 10), "W2": (-24, 0), "W3": (16, 10), "W4": (-24, 12),
        "W5": (24, 10), "E2": (24, -4), "E3": (16, -10),
        "E4": (12, 8), "F1": (-16, 8), "F2": (18, 0),
        "F4": (12, -10), "L1": (-16, -16), "L2": (10, 10), "L3": (0, -16),
        "F3": (10, 24),
        "L4": (0, 12),
    }
    _bbox = dict(facecolor="white", edgecolor="none", pad=0.15)
    for j, c in enumerate(CODES):
        if c not in D_OFF:
            continue
        dx, dy = D_OFF[c]
        ax[3].annotate(c, xy=(W[j], Hcv[j]), xytext=(dx, dy),
                       textcoords="offset points", fontsize=5, bbox=_bbox,
                       arrowprops=dict(arrowstyle="-", lw=0.4, color=INK))
    ax[3].set_xlabel("Entropy weight"); ax[3].set_ylabel("CV of quantified H")
    panel_title(ax[3], "D", "Weight vs indicator dispersion")

    # E: within-subsystem 100% stacked bars; wide segments labelled inside,
    # narrow segments leader-labelled outside-right (staggered, zero collision)
    y = np.arange(4)
    ax[4].set_xlim(0, 1.45)
    narrow = []
    for si, s in enumerate(SUB_ORDER):
        idx = SUBSYS[s]
        left = 0.0
        for k, j in enumerate(idx):
            wv = float(W[j])
            ax[4].barh(y[si], wv, left=left, height=0.6, color=SHADES[k],
                       edgecolor="white", linewidth=0.5)
            if wv >= 0.15:
                txt_col = "white" if k < 2 else INK
                ax[4].text(left + wv / 2, y[si], f"{CODES[j]}\n{wv:.2f}",
                           ha="center", va="center", fontsize=5.5, color=txt_col)
            else:
                narrow.append((y[si], CODES[j], wv, left + wv / 2))
            left += wv
    by_row = {}
    for rec in narrow:
        by_row.setdefault(rec[0], []).append(rec)
    for ry, recs in by_row.items():
        for n, (_, code, wv, cx) in enumerate(recs):
            band = 0.30 if n % 2 == 0 else -0.30
            ax[4].plot([cx, cx], [ry, ry + band], color=INK, lw=0.4)
            ax[4].plot([cx, 1.03], [ry + band, ry + band], color=INK, lw=0.4)
            ax[4].text(1.05, ry + band, f"{code} {wv:.2f}", ha="left",
                       va="center", fontsize=6, color=INK)
    ax[4].set_yticks(y); ax[4].set_yticklabels(LAB4)
    ax[4].set_xlabel("Within-subsystem weight (sum = 1.00)")
    panel_title(ax[4], "E", "Within-subsystem weight")

    # F: H distribution by subsystem
    data = [H[:, SUBSYS[s]].ravel() for s in SUB_ORDER]
    bp = ax[5].boxplot(data, tick_labels=LAB4, patch_artist=True,
                       medianprops=BOX_MED, whiskerprops=BOX_WHISK, capprops=BOX_CAP)
    for patch, s in zip(bp["boxes"], SUB_ORDER):
        patch.set_facecolor(COL[s]); patch.set_alpha(BOX_ALPHA)
    ax[5].set_ylabel("Quantified H")
    panel_title(ax[5], "F", "H distribution")

    fig.tight_layout()
    save(fig, "image4_redrawn")

# ================================================================ Fig5
def fig5():
    fig, ax = plt.subplots(2, 3, figsize=(7.09, 5.6))
    ax = ax.ravel()

    for k, lab in zip(KEY4, LAB4):
        ax[0].plot(YEARS, I[k], marker="o", ms=3.5, color=COL_IDX[k], label=lab)
    ax[0].plot(YEARS, T, marker="o", ms=4, color=COL["T"], lw=1.8, label="Composite T")
    ax[0].set_ylabel("Index"); legend_below(ax[0], ncol=3)
    panel_title(ax[0], "A", "Subsystem and composite")

    for k, lab in zip(KEY4, LAB4):
        ax[1].plot(YEARS, I[k]/I[k][0]*100, marker="o", ms=3.5, color=COL_IDX[k], label=lab)
    ax[1].plot(YEARS, T/T[0]*100, marker="o", ms=4, color=COL["T"], lw=1.8, label="Composite T")
    ax[1].axhline(100, ls="--", c="#95D7BC", lw=0.8)
    ax[1].set_ylabel("2013 = 100"); legend_below(ax[1], ncol=3)
    panel_title(ax[1], "B", "Rebased to 2013 = 100")

    bp = ax[2].boxplot([I[k] for k in KEY4] + [T], tick_labels=LAB4+["T"], patch_artist=True,
                       medianprops=BOX_MED, whiskerprops=BOX_WHISK, capprops=BOX_CAP)
    for patch, c in zip(bp["boxes"], [COL_IDX[k] for k in KEY4]+[COL["T"]]):
        patch.set_facecolor(c); patch.set_alpha(BOX_ALPHA)
    ax[2].set_xticklabels(LAB4+["T"], rotation=30, ha="right")
    ax[2].set_ylabel("Index")
    panel_title(ax[2], "C", "Distribution 2013-2024")

    # D: rebuilt polar radar (original Cartesian axes deleted first)
    fig.delaxes(ax[3])
    ax[3] = fig.add_subplot(2, 3, 4, polar=True)
    ang = np.linspace(0, 2*np.pi, 4, endpoint=False).tolist(); ang += ang[:1]
    radar = [(IDX_MAT[0], "2013", "#95D7BC", 1.0, 0.25),
             (IDX_MAT[-1], "2024", "#1B3B6F", 1.8, 0.18)]
    for vals, lab, c, lw, fa in radar:
        v = vals.tolist(); v += v[:1]
        ax[3].plot(ang, v, color=c, lw=lw, label=lab)
        ax[3].fill(ang, v, alpha=fa, color=c)
    ax[3].set_xticks(ang[:-1]); ax[3].set_xticklabels(LAB4, fontsize=8)
    ax[3].set_ylim(0, 1)
    ax[3].set_yticks([0.2, 0.4, 0.6, 0.8])
    ax[3].set_yticklabels(["0.2", "0.4", "0.6", "0.8"], fontsize=6,
                           bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax[3].set_rlabel_position(135)
    ax[3].spines["polar"].set_color("#B8C2C6"); ax[3].spines["polar"].set_linewidth(0.6)
    ax[3].grid(color="#D5DCDF", linewidth=0.6)
    legend_below(ax[3], ncol=2, bbox=(0.5, -0.14))
    panel_title(ax[3], "D", "Radar: 2013 vs 2024")

    colors_d = [COL["Food"] if v >= 0 else COL["Energy"] for v in D_T]
    ax[4].bar(YEARS[1:], D_T, color=colors_d)
    ax[4].axhline(0, c=INK, lw=0.8)
    ax[4].set_ylabel("Annual change in T")
    panel_title(ax[4], "E", "Annual change of composite")

    x = np.arange(4); w = 0.35
    ax[5].bar(x-w/2, IDX_MAT[0], w, label="2013", color="#95D7BC")
    ax[5].bar(x+w/2, IDX_MAT[-1], w, label="2024", color=COL["T"])
    ax[5].set_xticks(x); ax[5].set_xticklabels(LAB4, rotation=30, ha="right")
    ax[5].set_ylabel("Index"); legend_below(ax[5], ncol=2)
    panel_title(ax[5], "F", "Endpoint values 2013 vs 2024")

    fig.tight_layout()
    save(fig, "image5_redrawn")

# ================================================================ Fig6
def fig6():
    fig, ax = plt.subplots(2, 3, figsize=(7.09, 5.6))
    ax = ax.ravel()

    ax[0].bar(YEARS, C, color="#95D7BC", label="C")
    ax[0].set_ylabel("Coupling C", color=INK)
    axb = ax[0].twinx(); axb.plot(YEARS, D, marker="o", ms=3.5, color="#1768A4", label="D")
    axb.set_ylabel("Coordination D", color="#1768A4"); axb.grid(False)
    panel_title(ax[0], "A", "Coupling C and coordination D")

    ax[1].plot(YEARS, RANGE, marker="o", ms=3.5, color="#1768A4")
    ax[1].set_ylabel("Range among subsystems")
    panel_title(ax[1], "B", "Internal balance range")

    ax[2].scatter(T, D, c="#1768A4", s=15, zorder=3)
    ax[2].set_xlabel("Composite T"); ax[2].set_ylabel("Coordination D")
    panel_title(ax[2], "C", f"D against T (r = {CORR_DT:.3f})")

    ax[3].scatter(RANGE, D, c=COL["Food"], s=18, zorder=3)
    ax[3].set_xlabel("Subsystem range"); ax[3].set_ylabel("Coordination D")
    panel_title(ax[3], "D", "D against subsystem range")

    rank = np.argsort(np.argsort(-IDX_MAT, axis=1), axis=1) + 1  # 12 x 4
    S_K = 20
    for j in range(12):
        for i in range(4):
            r = int(rank[j, i])
            color = RANK_CMAP((r - 1) / 3)
            ax[4].scatter(i, j, s=S_K * (5 - r), color=color, edgecolor="white",
                          linewidth=0.6, zorder=3)
            txt_col = "white" if r <= 2 else INK
            ax[4].text(i, j, str(r), ha="center", va="center", fontsize=6, color=txt_col)
    ax[4].set_xticks(range(4)); ax[4].set_xticklabels(LAB4, rotation=20, ha="right")
    ax[4].set_yticks(range(12)); ax[4].set_yticklabels(YEARS, fontsize=6)
    ax[4].set_xlim(-0.6, 3.6)
    ax[4].set_ylim(11.7, -0.7)
    _pr = [plt.scatter([], [], s=S_K * (5 - r), color="#95D7BC", edgecolor="white")
           for r in (1, 2, 3, 4)]
    ax[4].legend(_pr, ["1", "2", "3", "4"], title="Rank (size)", loc="upper center",
                 ncol=4, fontsize=6, title_fontsize=6.5, frameon=False,
                 bbox_to_anchor=(0.5, -0.18))
    sm = plt.cm.ScalarMappable(cmap=RANK_CMAP, norm=plt.Normalize(1, 4))
    sm.set_array([])
    cb = fig.colorbar(sm, ax=ax[4], ticks=[1, 2, 3, 4], shrink=0.7)
    cb.set_label("Rank (1 = highest)", fontsize=8)
    cb.ax.tick_params(labelsize=7)
    panel_title(ax[4], "E", "Subsystem rank by year")

    ax[5].bar(["2013-16", "2017-20", "2021-24"], SUB_D, color=["#95D7BC", "#43A7CE", "#1B3B6F"])
    for i, v in enumerate(SUB_D): ax[5].text(i, v+0.008, f"{v:.3f}", ha="center", fontsize=7)
    ax[5].set_ylabel("Mean coordination D")
    panel_title(ax[5], "F", "Coordination by sub-period")

    fig.tight_layout()
    save(fig, "image6_redrawn")

# ================================================================ Fig7
def fig7():
    fig, ax = plt.subplots(2, 3, figsize=(7.09, 5.6))
    ax = ax.ravel()

    # A: waterfall
    running = T[0]
    ax[0].bar(0, T[0], color=COL["T"])
    ax[0].bar(5, T[-1], color=COL["T"])
    for i, k in enumerate(KEY4, start=1):
        v = CONTRIB[k]
        ax[0].bar(i, v, bottom=running if v >= 0 else running+v, color=COL_IDX[k])
        running += v
    ax[0].set_xticks(range(6))
    ax[0].set_xticklabels(["2013", "ΔW", "ΔE", "ΔF", "ΔL", "2024"], rotation=30, ha="right")
    ax[0].set_ylabel("Composite T")
    panel_title(ax[0], "A", "Waterfall of change in T")

    # B: sub-period stacked contributions (endpoint/4)
    plabels = ["2013–16", "2017–20", "2021–24"]
    bottom = np.zeros(3)
    for k, lab in zip(KEY4, LAB4):
        v = np.array([PERIOD_CONTRIB[p][k] for p in PERIOD_CONTRIB])
        ax[1].bar(plabels, v, bottom=bottom, color=COL_IDX[k], label=lab)
        bottom += v
    ax[1].axhline(0, c=INK, lw=0.8)
    ax[1].tick_params(axis="x", rotation=20)
    ax[1].set_ylabel("Contribution to change"); legend_below(ax[1], ncol=4)
    panel_title(ax[1], "B", "Sub-period contributions")

    # C: net-share donut (legend external below)
    vals = [CONTRIB[k] for k in KEY4]
    wedges, _ = ax[2].pie([abs(v) for v in vals],
                          colors=[COL_IDX[k] for k in KEY4],
                          wedgeprops=dict(width=0.42, edgecolor="white"))
    ax[2].legend(wedges, [f"{lab} {SHARE_NET[k]*100:.1f}%" for k, lab in zip(KEY4, LAB4)],
                 loc="upper center", ncol=2, fontsize=7, frameon=False,
                 bbox_to_anchor=(0.5, -0.12))
    panel_title(ax[2], "C", "Net contribution shares")

    # D: annual increments
    for k, lab in zip(KEY4, LAB4):
        ax[3].plot(YEARS[1:], np.diff(I[k]), marker="o", ms=3, color=COL_IDX[k], label=lab)
    ax[3].axhline(0, c=INK, lw=0.8)
    ax[3].set_ylabel("Annual increment"); legend_below(ax[3], ncol=4)
    panel_title(ax[3], "D", "Annual subsystem increments")

    # E: actual T vs excl land
    excl_L = np.column_stack([Iw, Ie, If]).mean(axis=1)
    ax[4].plot(YEARS, T, marker="o", ms=3.5, color=COL["T"], label="Actual T")
    ax[4].plot(YEARS, excl_L, marker="s", ms=3, ls="--", color=COL["Land"], label="Excl. land")
    ax[4].set_ylabel("Composite T"); legend_below(ax[4], ncol=2)
    panel_title(ax[4], "E", "T with and without land")

    # F: bubble chart of sub-period contribution by subsystem
    Mmat = np.array([[PERIOD_CONTRIB[p][k] for p in PERIOD_CONTRIB] for k in KEY4])
    POS_C, NEG_C = "#1B3B6F", "#43A7CE"
    SIZE_K = 2200
    for i in range(4):
        for j in range(3):
            v = Mmat[i, j]
            bc = POS_C if v >= 0 else NEG_C
            ax[5].scatter(j, i, s=max(SIZE_K * abs(v), 18), color=bc,
                          edgecolor="white", linewidth=0.6, zorder=3)
            ax[5].text(j + 0.18, i, f"{v:.3f}", ha="left", va="center",
                       fontsize=6, color=INK)
    ax[5].set_xticks(range(3)); ax[5].set_xticklabels(["P1", "P2", "P3"])
    ax[5].set_yticks(range(4)); ax[5].set_yticklabels(LAB4)
    ax[5].set_xlim(-0.6, 2.9); ax[5].set_ylim(3.7, -0.7)
    ax[5].set_xlabel("Sub-period")
    _proxy = [plt.scatter([], [], s=SIZE_K * r, color="#95D7BC", edgecolor="white")
              for r in (0.02, 0.05, 0.10)]
    ax[5].legend(_proxy, ["0.02", "0.05", "0.10"], title="|Contribution|",
                 loc="upper center", ncol=3, fontsize=6, title_fontsize=6.5,
                 frameon=False, bbox_to_anchor=(0.5, -0.22))
    panel_title(ax[5], "F", "Contribution bubbles")

    fig.tight_layout()
    save(fig, "image7_redrawn")

# ================================================================ Fig8
def fig8():
    fig, ax = plt.subplots(2, 3, figsize=(7.09, 5.6))
    ax = ax.ravel()

    order = np.argsort(-M_MEAN)
    bar_cols = [COL[SUB_OF[CODES[i]]] for i in order][::-1]
    ax[0].barh([CODES[i] for i in order][::-1], M_MEAN[order][::-1], color=bar_cols)
    xmax = M_MEAN.max()
    for ri, i in enumerate(order[::-1]):
        ax[0].text(M_MEAN[i]+0.002, ri, f"{M_MEAN[i]:.3f}", va="center", fontsize=6)
    ax[0].set_xlim(0, xmax*1.12)
    ax[0].set_xlabel("Mean obstacle degree")
    panel_title(ax[0], "A", "Mean obstacle degree")

    im = ax[1].imshow(M.T, cmap=HEAT_RAMP, aspect="auto")
    ax[1].set_yticks(range(17)); ax[1].set_yticklabels(CODES, fontsize=6)
    ax[1].set_xticks(range(12)); ax[1].set_xticklabels(YEARS, rotation=45, fontsize=6)
    panel_title(ax[1], "B", "Obstacle degree by year")

    ax[2].stackplot(YEARS, [sub_M_share[s].values for s in SUB_ORDER],
                    labels=SUB_ORDER, colors=[COL[s] for s in SUB_ORDER])
    legend_below(ax[2], ncol=4)
    ax[2].set_ylabel("Subsystem obstacle share")
    panel_title(ax[2], "C", "Subsystem obstacle share")

    _dcol = {"E4": "#137741", "L2": "#1768A4", "F2": "#43A7CE", "F3": "#43A7CE"}
    _dls = {"E4": "-", "L2": "-", "F2": "-", "F3": "--"}
    for code in ["E4", "L2", "F2", "F3"]:
        j = CODES.index(code)
        ax[3].plot(YEARS, M[:, j], marker="o", ms=3, color=_dcol[code],
                   linestyle=_dls[code], label=code)
    legend_below(ax[3], ncol=4)
    ax[3].set_ylabel("Obstacle degree")
    panel_title(ax[3], "D", "Four leading indicators")

    ecol = [COL[SUB_OF[c]] for c in CODES]
    # Static de-overplotting offset (data coords) for the unlabelled dense
    # bottom cluster; the 9 labelled indicators stay at their true coordinates.
    E_OFF = {"E1": (-0.0322, -0.0032), "F4": (-0.0479, -0.0007),
             "L1": (-0.0317, 0.0040), "W2": (-0.0059, -0.0039),
             "L3": (-0.0096, 0.0001), "E2": (-0.0398, 0.0018),
             "W4": (0.0064, -0.0090), "W5": (-0.0181, 0.0041)}
    XE = [W[j] + E_OFF.get(c, (0, 0))[0] for j, c in enumerate(CODES)]
    YE = [M_MEAN[j] + E_OFF.get(c, (0, 0))[1] for j, c in enumerate(CODES)]
    ax[4].scatter(XE, YE, c=ecol, s=10, zorder=3)
    KEEP_E = {"E4", "L2", "F2", "F3", "L4", "W1", "W3", "F1", "E3"}
    for j, c in enumerate(CODES):
        if c not in KEEP_E:
            continue
        dx, dy = _SCAT_OFF[c]
        ax[4].annotate(c, (W[j], M_MEAN[j]), fontsize=5.5, xytext=(dx, dy),
                       textcoords="offset points")
    ax[4].set_xlabel("Entropy weight"); ax[4].set_ylabel("Mean obstacle degree")
    panel_title(ax[4], "E", "Weight vs obstacle")

    # F: six leading indicators by 2013 obstacle degree, compared 2013 vs 2024
    top6 = np.argsort(-M[0])[:6]
    x = np.arange(6); w = 0.35
    ax[5].bar(x-w/2, M[0, top6], w, label="2013", color="#95D7BC")
    ax[5].bar(x+w/2, M[-1, top6], w, label="2024", color="#1B3B6F")
    ax[5].set_xticks(x); ax[5].set_xticklabels([CODES[i] for i in top6])
    legend_below(ax[5], ncol=2)
    ax[5].set_ylabel("Obstacle degree")
    panel_title(ax[5], "F", "Top-six obstacles of 2013: 2013 vs 2024")

    fig.tight_layout()
    save(fig, "image8_redrawn")

# ================================================================ Fig9
def fig9():
    fig, ax = plt.subplots(2, 3, figsize=(7.09, 5.6))
    ax = ax.ravel()

    keys = KEY4 + ["T"]
    x = np.arange(5); w = 0.35
    ax[0].bar(x-w/2, [CV_RAW_L[k] for k in keys], w, label="Raw CV", color="#95D7BC")
    ax[0].bar(x+w/2, [CV_DET_L[k] for k in keys], w, label="Detrended CV", color="#1B3B6F")
    ax[0].set_xticks(x); ax[0].set_xticklabels(["W", "E", "F", "L", "T"])
    legend_below(ax[0], ncol=2)
    ax[0].set_ylabel("Coefficient of variation")
    panel_title(ax[0], "A", "Raw vs detrended CV")

    r2_col = ["#1B3B6F", "#137741", "#43A7CE", "#1768A4", "#2F9E5A"]
    ax[1].bar(["W", "E", "F", "L", "T"], [R2_L[k] for k in keys], color=r2_col)
    for i, k in enumerate(keys): ax[1].text(i, R2_L[k]+0.02, f"{R2_L[k]:.2f}", ha="center", fontsize=6.5)
    ax[1].set_ylabel("R² of linear trend")
    panel_title(ax[1], "B", "Trend goodness of fit")

    excl = {"Iw": np.column_stack([LED_I["Ie"], LED_I["If"], LED_I["Il"]]).mean(1),
            "Ie": np.column_stack([LED_I["Iw"], LED_I["If"], LED_I["Il"]]).mean(1),
            "If": np.column_stack([LED_I["Iw"], LED_I["Ie"], LED_I["Il"]]).mean(1),
            "Il": np.column_stack([LED_I["Iw"], LED_I["Ie"], LED_I["If"]]).mean(1)}
    for k, lab in zip(KEY4, LAB4):
        ax[2].plot(YEARS, excl[k], marker="o", ms=3, color=COL_IDX[k], label=f"Without {lab}")
    ax[2].plot(YEARS, LED_I["T"], c=COL["T"], lw=1.6, label="Actual T")
    ax[2].set_xticks([2013, 2016, 2019, 2022])
    ax[2].tick_params(axis="x", rotation=30)
    legend_below(ax[2], ncol=3, bbox=(0.5, -0.22))
    ax[2].set_ylabel("Composite T")
    panel_title(ax[2], "C", "Leave-one-out")

    sx, sT, sD = SWEEP_L
    ax[3].plot(sx, sT, color=COL["T"], label="2024 T")
    ax[3].plot(sx, sD, color="#1768A4", label="2024 D")
    ax[3].axhline(MAX_T_PREV_L, ls="--", c="#95D7BC", lw=0.8, label="2013-23 peak T")
    ax[3].axvline(17.49, ls=":", c="#1768A4", lw=1, label="D ≥ 0.80: 17.5%")
    ax[3].axvline(19.44, ls=":", c=COL["T"], lw=1, label="T > peak: 19.4%")
    ax[3].axvline(20.2, ls="--", c="#2F9E5A", lw=1, label="2023 baseline 20.2%")
    ax[3].set_xlabel("New-energy generation share (%)"); ax[3].set_ylabel("Index")
    legend_below(ax[3], ncol=2, bbox=(0.5, -0.22))
    panel_title(ax[3], "D", "New-energy share sensitivity")

    ax[4].bar(["W", "E", "F", "L"], [VAR_SHARE_L[k] for k in KEY4], color=[COL_IDX[k] for k in KEY4])
    for i, k in enumerate(KEY4): ax[4].text(i, VAR_SHARE_L[k]+0.01, f"{VAR_SHARE_L[k]*100:.1f}%", ha="center", fontsize=6.5)
    ax[4].set_ylabel("Variance share")
    panel_title(ax[4], "E", "Variance contribution")

    bp = ax[5].boxplot([GROWTH_L[k] for k in KEY4], tick_labels=["W", "E", "F", "L"], patch_artist=True,
                       medianprops=BOX_MED, whiskerprops=BOX_WHISK, capprops=BOX_CAP)
    for patch, s in zip(bp["boxes"], SUB_ORDER):
        patch.set_facecolor(COL[s]); patch.set_alpha(BOX_ALPHA)
    ax[5].axhline(0, c=INK, lw=0.8)
    ax[5].set_ylabel("Annual growth rate")
    panel_title(ax[5], "F", "Growth-rate distribution")

    fig.tight_layout()
    save(fig, "image9_redrawn")

if __name__ == "__main__":
    fig4(); fig5(); fig6(); fig7(); fig8(); fig9()
    print("Data figures saved to", OUT)
