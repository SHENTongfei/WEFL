"""Redraw Figure 3 (WEFL six bidirectional mechanisms), publication-ready style."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

COL = {
    "W": "#3E7C93",
    "E": "#B26B3F",
    "F": "#5F8A5B",
    "L": "#7A6294",
}
FILL = {
    "W": "#EAF2F4",
    "E": "#F7EEE6",
    "F": "#EDF3EC",
    "L": "#F1ECF5",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

fig, ax = plt.subplots(figsize=(13.5, 10.2), dpi=300)
ax.set_xlim(-1.45, 1.45)
ax.set_ylim(-1.10, 1.10)
ax.set_aspect("equal")
ax.axis("off")
fig.patch.set_facecolor("white")

nodes = {
    "W": (-0.92, 0.78, "Water", "5 indicators"),
    "E": (0.92, 0.78, "Energy", "4 indicators"),
    "F": (-0.92, -0.78, "Food", "4 indicators"),
    "L": (0.92, -0.78, "Land", "4 indicators"),
}
BW, BH = 0.68, 0.42

# ----- Flat node cards -----
for key, (cx, cy, name, sub) in nodes.items():
    card = FancyBboxPatch(
        (cx - BW / 2, cy - BH / 2), BW, BH,
        boxstyle="round,pad=0.015,rounding_size=0.12",
        linewidth=2.6, edgecolor=COL[key], facecolor=FILL[key], zorder=3
    )
    ax.add_patch(card)
    ax.text(cx, cy + 0.036, name, ha="center", va="center", fontsize=42,
            fontweight="bold", color="#17212B", zorder=5)
    ax.text(cx, cy - 0.125, sub, ha="center", va="center", fontsize=19,
            color="#4B5563", zorder=5)

edges = [
    ("W", "E", "Extraction, processing\n& refining"),
    ("E", "W", "Abstraction, use,\ntreatment & distribution"),
    ("W", "F", "Production\n& processing"),
    ("F", "W", "Water-saving\nirrigation &\ngrain trade"),
    ("E", "F", "Biomass\nenergy"),
    ("F", "E", "Production, transport\n& processing"),
    ("L", "W", "Carrying, retention\n& purification"),
    ("W", "L", "Affects land\nproductivity"),
    ("L", "E", "Carrying\ncapacity"),
    ("E", "L", "Land development\n& use"),
    ("F", "L", "Affects farmland\nquality"),
    ("L", "F", "Carrying"),
]


def line_points(src, dst):
    sx, sy, _, _ = nodes[src]
    tx, ty, _, _ = nodes[dst]
    dx, dy = tx - sx, ty - sy
    if abs(dx) > abs(dy):
        stop = BW / 2 + 0.055
        x0 = sx + (stop if dx > 0 else -stop)
        x1 = tx - (stop if dx > 0 else -stop)
        return (x0, sy), (x1, ty)
    if abs(dy) > abs(dx):
        stop = BH / 2 + 0.055
        y0 = sy + (stop if dy > 0 else -stop)
        y1 = ty - (stop if dy > 0 else -stop)
        return (sx, y0), (sx, y1)
    L = (dx * dx + dy * dy) ** 0.5
    stop = 0.415
    return (sx + dx / L * stop, sy + dy / L * stop), (tx - dx / L * stop, ty - dy / L * stop)


def is_forward(src, dst):
    order = {"W": 0, "E": 1, "F": 2, "L": 3}
    return order[src] < order[dst]


anchors = {
    ("W", "E"): (0.00, 0.935),
    ("E", "W"): (0.00, 0.620),
    ("W", "F"): (-0.86, 0.31),
    ("F", "W"): (-1.01, -0.30),
    ("E", "F"): (0.44, 0.33),
    ("F", "E"): (-0.36, -0.27),
    ("L", "W"): (0.38, -0.36),
    ("W", "L"): (-0.34, 0.328),
    ("L", "E"): (0.87, -0.31),
    ("E", "L"): (1.01, 0.30),
    ("F", "L"): (0.02, -0.600),
    ("L", "F"): (0.02, -0.935),
}

for src, dst, label in edges:
    (x0, y0), (x1, y1) = line_points(src, dst)
    dx, dy = x1 - x0, y1 - y0
    L = (dx * dx + dy * dy) ** 0.5
    nx, ny = -dy / L, dx / L
    sign = 1 if is_forward(src, dst) else -1
    off = 0.052
    ox, oy = nx * off * sign, ny * off * sign
    arrow = FancyArrowPatch(
        (x0 + ox, y0 + oy), (x1 + ox, y1 + oy),
        arrowstyle="-|>", mutation_scale=17,
        linewidth=1.8, color=COL[src], alpha=0.92,
        shrinkA=0, shrinkB=0, zorder=2,
        joinstyle="round", capstyle="round"
    )
    ax.add_patch(arrow)

for src, dst, label in edges:
    lx, ly = anchors[(src, dst)]
    ax.text(
        lx, ly, label, ha="center", va="center", fontsize=23.0,
        color="#17212B", linespacing=1.12, zorder=6,
        bbox=dict(boxstyle="square,pad=0.14", facecolor="white", edgecolor="none")
    )

plt.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.005)
out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(out_dir, exist_ok=True)
out_png = os.path.join(out_dir, "image3.png")
out_pdf = os.path.join(out_dir, "image3.pdf")
fig.savefig(out_png, dpi=350, facecolor="white", bbox_inches="tight", pad_inches=0.04)
fig.savefig(out_pdf, facecolor="white", bbox_inches="tight", pad_inches=0.04)
plt.close(fig)
print("saved", out_png, out_pdf)
