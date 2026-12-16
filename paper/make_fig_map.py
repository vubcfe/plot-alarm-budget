import os
"""Fig. 2: study areas. (a) Vietnam, (b) the ten coffee sites, (c) Portugal with the 197 olive cells."""
import json
from pathlib import Path
import h5py, numpy as np, pandas as pd, pyproj
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.ticker
from matplotlib.patches import Polygon as MPoly, Rectangle

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
INK, INK2, BLUE, ORANGE = "#191919", "#666666", "#257de0", "#f47230"
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 9.5, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})
countries = json.load(open(HERE / "mapdata" / "ne_50m_admin_0_countries.geojson"))["features"]


def draw(ax, names, fc="#f2f2f2"):
    for f in countries:
        nm = f["properties"].get("ADMIN") or f["properties"].get("NAME")
        g = f["geometry"]; polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        for p in polys:
            ax.add_patch(MPoly(np.array(p[0]), closed=True, fc=fc if nm in names else "#ffffff", ec="#9c9c9c", lw=0.5))


fig, axs = plt.subplots(1, 3, figsize=(7.4, 3.3), gridspec_kw=dict(width_ratios=[0.8, 1.15, 1.0]))
# (a) Vietnam
ax = axs[0]; draw(ax, {"Vietnam"})
ax.plot(107.93, 14.52, marker="*", ms=10, color=ORANGE, mec=INK, mew=0.4)
ax.set_xlim(101.5, 110.5); ax.set_ylim(8, 23.6); ax.set_aspect("equal"); ax.set_title("(a) Vietnam", loc="left", color=INK)
ax.text(108.3, 14.52, "Dak Ha", va="center", color=INK, fontsize=8.5)
# (b) coffee sites
ax = axs[1]
tr = pyproj.Transformer.from_crs("EPSG:32648", "EPSG:4326", always_xy=True)
f = h5py.File(os.path.join(os.environ.get("VICOFFEE_DIR", "data/external/ViCoffee-S2"), "release_v3/data/s2_10m_2023_2025.h5"), "r")
z = np.load(ROOT / "results" / "series.npz"); site = z["site"]
for p in sorted(f["labeled"]):
    a = f["labeled"][p].attrs; h, w = f["labeled"][p]["SCL"].shape[1:]
    x0, y1 = a["x0"], a["y1"]; xs = [x0, x0 + 10 * w, x0 + 10 * w, x0]; ys = [y1, y1, y1 - 10 * h, y1 - 10 * h]
    lo, la = tr.transform(xs, ys)
    ax.add_patch(MPoly(np.c_[lo, la], closed=True, fc=BLUE, ec=INK, lw=0.4, alpha=0.85))
    left = p in ("p03", "p08", "p05")
    ax.text(min(lo) - 0.003 if left else max(lo) + 0.003, np.mean(la), f"{p} ({int((site == p).sum())})", fontsize=8,
            va="center", ha="right" if left else "left", color=INK)
ax.set_xlim(107.835, 107.985); ax.set_ylim(14.42, 14.57); ax.set_aspect("equal")
ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4)); ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
ax.set_title("(b) Coffee sites (plots)", loc="left", color=INK); ax.tick_params(labelsize=8)
# (c) Portugal
ax = axs[2]; draw(ax, {"Portugal"})
cells = pd.read_parquet(ROOT / "data_pt" / "cells.parquet")
tp = pyproj.Transformer.from_crs("EPSG:3763", "EPSG:4326", always_xy=True)
L = 5120
for r in cells.itertuples():
    xs = [r.cx * L, (r.cx + 1) * L, (r.cx + 1) * L, r.cx * L]; ys = [r.cy * L, r.cy * L, (r.cy + 1) * L, (r.cy + 1) * L]
    lo, la = tp.transform(xs, ys)
    ax.add_patch(MPoly(np.c_[lo, la], closed=True, fc=BLUE, ec=BLUE, lw=0.3))
vfile = ROOT / "data_vine" / "cells.parquet"
nv = 0
if vfile.exists():
    vc = pd.read_parquet(vfile); nv = len(vc)
    for r in vc.itertuples():
        xs = [r.cx * L, (r.cx + 1) * L, (r.cx + 1) * L, r.cx * L]; ys = [r.cy * L, r.cy * L, (r.cy + 1) * L, (r.cy + 1) * L]
        lo, la = tp.transform(xs, ys)
        ax.add_patch(MPoly(np.c_[lo, la], closed=True, fc="#00b894", ec="#00b894", lw=0.3))
    ax.legend([MPoly([[0, 0]], fc=BLUE, ec=BLUE), MPoly([[0, 0]], fc="#00b894", ec="#00b894")],
              [f"olive ({len(cells)})", f"vineyard ({nv})"], loc="lower right", fontsize=8, frameon=False, handlelength=1)
ax.set_xlim(-9.7, -6.0); ax.set_ylim(36.8, 42.3); ax.set_aspect("equal")
ax.set_title("(c) Portuguese cells", loc="left", color=INK); ax.tick_params(labelsize=8)
# scale bars (length at the latitude of the panel)
axs[1].plot([107.845, 107.845 + 2 / (111.32 * np.cos(np.radians(14.45)))], [14.428, 14.428], color=INK, lw=1.5)
axs[1].text(107.845 + 1 / (111.32 * np.cos(np.radians(14.45))), 14.432, "2 km", ha="center", va="bottom", fontsize=8, color=INK)
axs[2].plot([-9.5, -9.5 + 50 / (111.32 * np.cos(np.radians(37.2)))], [37.0, 37.0], color=INK, lw=1.5)
axs[2].text(-9.5 + 25 / (111.32 * np.cos(np.radians(37.2))), 37.08, "50 km", ha="center", va="bottom", fontsize=8, color=INK)
for a in axs:
    a.set_xlabel("longitude (°)"); a.tick_params(labelsize=8)
    for s in a.spines.values():
        s.set_linewidth(0.5)
axs[0].set_ylabel("latitude (°N)")
fig.tight_layout()
fig.savefig(HERE / "figures" / "fig2_map.pdf"); fig.savefig(HERE / "figures" / "fig2_map.png", dpi=200)
print("ok")
