import os
"""Build per-plot index series for all 1075 screened ViCoffee-S2 polygons (data preparation only; no outcome).

Output: results/series.npz with
  dates (K,) str, site (N,), tile (N,), poly (N,), area_ha (N,), n_px (N,), n_inner (N,),
  clear (N, K) fraction of plot pixels clear (SCL 4 or 5),
  ndvi (N, K), ndmi (N, K): median over clear plot pixels (NaN when no clear pixel),
  ndvi_in (N, K): same over inner pixels (plot pixels whose 4-neighbours are in the plot),
  review (N,) visual review decision or '' (not reviewed), sample (N,) 'screened'/'control'/'',
  screened (N, 3) yearly dry-season screening flags.
Recipe follows the dataset QA and journals/vlm_alert_triage_26_16/code/00_evidence.py.
"""
import csv, json
from pathlib import Path
import h5py, numpy as np
from rasterio.features import rasterize
from rasterio.transform import Affine
from shapely.geometry import Polygon

ROOT = Path(__file__).resolve().parents[1]
DS = Path(os.environ.get("VICOFFEE_DIR", "data/external/ViCoffee-S2"))
REL = DS / "release_v3"

scr = list(csv.DictReader(open(REL / "qa/polygon_screening.csv")))
rev = {(r["pid"], r["tile"], r["polygon"]): r for r in csv.DictReader(open(REL / "qa/screening_review.csv"))}
f = h5py.File(REL / "data/s2_10m_2023_2025.h5", "r")
dates = np.array([d.decode() for d in f["dates"][:]])
bands = f.attrs["bands"].split(",")
b = {k: bands.index(k) for k in bands}
K = len(dates)

rows, CL, NV, NM, NI = [], [], [], [], []
for pid in sorted({r["pid"] for r in scr}):
    g = f[f"labeled/{pid}"]
    X = g["X"][:].astype("f4") / 1e4
    S = g["SCL"][:]
    clear = np.isin(S, (4, 5))
    red, nir, sw = X[:, b["B04"]], X[:, b["B08"]], X[:, b["B11"]]
    ndvi = np.where(clear, (nir - red) / (nir + red + 1e-6), np.nan)
    ndmi = np.where(clear, (nir - sw) / (nir + sw + 1e-6), np.nan)
    h, w = S.shape[1:]
    tf = Affine(10, 0, g.attrs["x0"], 0, -10, g.attrs["y1"])
    shapes, meta = [], {}
    for fp in sorted((DS / "polygon_json_simple").glob(f"{pid}__2025-01__*.json")):
        d = json.loads(fp.read_text()); gs = d["gsd_m"]; tx0, _, _, ty1 = d["bbox_utm"]
        for k, r in enumerate(d["rings"]):
            shapes.append((Polygon([(tx0 + a * gs, ty1 - c * gs) for a, c in r["points"]]), len(meta) + 1))
            meta[(d["tile"], str(k + 1))] = len(meta) + 1
    ids = rasterize(shapes, out_shape=(h, w), transform=tf, dtype="int32")
    for r in [r for r in scr if r["pid"] == pid]:
        m = ids == meta[(r["tile"], r["polygon"])]
        inner = m & np.roll(m, 1, 0) & np.roll(m, -1, 0) & np.roll(m, 1, 1) & np.roll(m, -1, 1)
        c = clear[:, m].mean(1)
        with np.errstate(all="ignore"):
            nv = np.nanmedian(ndvi[:, m], 1); nm = np.nanmedian(ndmi[:, m], 1)
            ni = np.nanmedian(ndvi[:, inner], 1) if inner.sum() >= 2 else np.full(K, np.nan)
        rv = rev.get((r["pid"], r["tile"], r["polygon"]), {})
        rows.append(dict(site=pid, tile=r["tile"], poly=r["polygon"], area_ha=float(r["area_ha"]), n_px=int(m.sum()),
                         n_inner=int(inner.sum()), review=rv.get("review", ""), sample=rv.get("sample", ""),
                         screened=[int(r[f"screened_{y}"]) for y in ("2023", "2024", "2025")]))
        CL.append(c); NV.append(nv); NM.append(nm); NI.append(ni)
    del X, S, clear, ndvi, ndmi
    print(pid, flush=True)

out = ROOT / "results" / "series.npz"
np.savez_compressed(out.with_suffix(".tmp.npz"), dates=dates,
                    **{k: np.array([r[k] for r in rows]) for k in ("site", "tile", "poly", "area_ha", "n_px", "n_inner", "review", "sample", "screened")},
                    clear=np.array(CL, "f4"), ndvi=np.array(NV, "f4"), ndmi=np.array(NM, "f4"), ndvi_in=np.array(NI, "f4"))
out.with_suffix(".tmp.npz").replace(out)
print("plots", len(rows), "dates", K)
