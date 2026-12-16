import os
"""Fig. 3: two coffee plots in S24, chosen by fixed rules.
(a) Verified stable plot of the random (control) stratum alarmed by CuSum: the one with the median CuSum alarm date.
(b) Plot lost from 2024 alarmed by K4@0.10: the one with the median K4 alarm date.
"""
import datetime as dt, os, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "src"))
from monitors import drop_cusum, robust_z, capped, run_nrt, common_shock

INK, INK2, BLUE, ORANGE, AQUA = "#191919", "#666666", "#257de0", "#f47230", "#00b894"
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.size": 9.5, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK})
z = np.load(ROOT / "results" / "series.npz")
dates = [dt.date.fromisoformat(s) for s in z["dates"]]; yr = np.array([d.year for d in dates])
y = np.where(z["clear"] >= 0.5, z["ndvi"], np.nan); site = z["site"]; review = z["review"]; sample = z["sample"]
hist, mon = np.where(yr == 2023)[0], np.where(yr == 2024)[0]
M, valid = drop_cusum(y, site, hist, mon)
a4, w4 = capped(robust_z(M, site, valid), site, valid, 0.10, 6.0, schedule="linear")
r, sg, ok = run_nrt("cusum", y, dates, hist, mon, trend=False)
hit = (r >= 1) & ok[:, None]; wc = np.where(hit.any(1), hit.argmax(1), -1)
cand_a = np.where((review == "stable_coffee") & (sample == "control") & (wc >= 0))[0]
ia = cand_a[np.argsort(wc[cand_a], kind="stable")[len(cand_a) // 2]]
cand_b = np.where((review == "lost_from_2024") & a4)[0]
ib = cand_b[np.argsort(w4[cand_b], kind="stable")[len(cand_b) // 2]]
c = common_shock(y, site)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6), sharey=True)
for ax, i, title in ((axs[0], ia, "(a) Verified stable plot (random stratum)"), (axs[1], ib, "(b) Plot lost in 2024")):
    t = np.array(dates)
    m = np.isfinite(y[i])
    ax.axvspan(dt.date(2024, 1, 1), dt.date(2024, 12, 31), color="#f2f2f2", lw=0)
    ax.plot(t[m], c[site == site[i]][0][m] if False else c[i][m], color=INK2, lw=1, ls="--", label="site median $c(t)$")
    ax.plot(t[m], y[i][m], color=INK, lw=1.2, marker="o", ms=2.5, label="plot NDVI")
    if wc[i] >= 0:
        ax.axvline(dates[mon[wc[i]]], color=ORANGE, lw=1.5, label="CuSum alarm (nominal 5%)")
    if a4[i]:
        ax.axvline(dates[mon[w4[i]]], color=BLUE, lw=1.5, label="K4 alarm ($\\alpha$ = 0.10)")
    ax.set_title(title, loc="left", color=INK); ax.set_xlim(dt.date(2023, 1, 1), dt.date(2024, 12, 31))
    ax.text(dt.date(2023, 6, 20), 0.12, "history", color=INK2); ax.text(dt.date(2024, 6, 20), 0.12, "season", color=INK2)
    ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter("%b %Y")); ax.xaxis.set_major_locator(matplotlib.dates.MonthLocator((1, 7)))
axs[0].set_ylabel("NDVI"); axs[0].set_ylim(0.05, 0.95)
h1, l1 = axs[0].get_legend_handles_labels(); h2, l2 = axs[1].get_legend_handles_labels()
H = dict(zip(l1 + l2, h1 + h2))
fig.legend(H.values(), H.keys(), loc="lower center", ncol=4, frameon=False, fontsize=8.5)
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(HERE / "figures" / "fig3_examples.pdf"); fig.savefig(HERE / "figures" / "fig3_examples.png", dpi=200)

# ---- Sentinel-2 true-colour chips of the same two plots (Fig. 3, lower row), dates chosen by a fixed rule:
# in February-March of 2023 (history) and of 2024 (season), among the dates on which the whole plot is clear, the one
# with the lowest scene cloud cover (earliest on ties); a fixed 32 x 32 pixel window centred on the plot. Polygons rasterised exactly as in src/build_series.py.
import json, h5py
from rasterio.features import rasterize
from rasterio.transform import Affine
from shapely.geometry import Polygon
DS = Path(os.environ.get("VICOFFEE_DIR", "data/external/ViCoffee-S2"))
f5 = h5py.File(DS / "release_v3/data/s2_10m_2023_2025.h5", "r"); bands = f5.attrs["bands"].split(",")
cc_scene = f5["cloud_cover"][:]
mo = np.array([d.month for d in dates])


def plot_mask(i):
    pid = str(site[i]); g = f5[f"labeled/{pid}"]; h, w = g["SCL"].shape[1:]
    tf = Affine(10, 0, g.attrs["x0"], 0, -10, g.attrs["y1"]); shapes, meta = [], {}
    for fp in sorted((DS / "polygon_json_simple").glob(f"{pid}__2025-01__*.json")):
        d = json.loads(fp.read_text()); gs = d["gsd_m"]; tx0, _, _, ty1 = d["bbox_utm"]
        for k, r_ in enumerate(d["rings"]):
            shapes.append((Polygon([(tx0 + a * gs, ty1 - c_ * gs) for a, c_ in r_["points"]]), len(meta) + 1))
            meta[(d["tile"], str(k + 1))] = len(meta) + 1
    ids = rasterize(shapes, out_shape=(h, w), transform=tf, dtype="int32")
    return g, ids == meta[(str(z["tile"][i]), str(z["poly"][i]))]


fig2, axc = plt.subplots(1, 4, figsize=(7.2, 2.2))
panel = 0
chosen = {}
for i, lab in ((ia, "a"), (ib, "b")):
    g, m = plot_mask(i)
    rr, cc = np.where(m); rc, ccn = int(round(rr.mean())), int(round(cc.mean()))
    r0, c0 = max(rc - 16, 0), max(ccn - 16, 0); r1, c1 = r0 + 32, c0 + 32
    for year in (2023, 2024):
        cand = np.where((yr == year) & np.isin(mo, (2, 3)))[0]
        full = cand[z["clear"][i, cand] >= z["clear"][i, cand].max() - 1e-9]
        k = full[np.argmin(cc_scene[full])]
        X = g["X"][k, :, r0:r1, c0:c1].astype("f4") / 1e4
        rgb = np.stack([X[bands.index(b_)] for b_ in ("B04", "B03", "B02")], -1)
        rgb = np.clip(rgb / 0.18, 0, 1) ** (1 / 1.4)
        ax = axc[panel]; ax.imshow(rgb, interpolation="nearest")
        ax.contour(m[r0:r1, c0:c1].astype(float), levels=[0.5], colors=["#ffd400"], linewidths=1.2)
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(f"({'cdef'[panel]}) plot {lab}, {dates[k].day} {dates[k].strftime('%b')} {year}", loc="left", fontsize=8.5, color=INK)
        ax.plot([1, 11], [rgb.shape[0] - 3] * 2, color="white", lw=2); ax.text(6, rgb.shape[0] - 4.5, "100 m", color="white", ha="center", fontsize=7.5)
        chosen[f"{lab}_{year}"] = str(dates[k]); panel += 1
fig2.tight_layout()
fig2.savefig(HERE / "figures" / "fig3_chips.pdf"); fig2.savefig(HERE / "figures" / "fig3_chips.png", dpi=200)
print("chips", chosen)
print("plots", z["site"][ia], z["poly"][ia], "cusum", dates[mon[wc[ia]]], "K4", a4[ia], "|", z["site"][ib], z["poly"][ib], "K4", dates[mon[w4[ib]]], "cusum", wc[ib] >= 0)
