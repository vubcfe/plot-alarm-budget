"""PT-olive: per parcel and job (cell, S2 item), median NDVI over clear pixels. Resumable; no imagery kept on disk.

Usage: pt_fetch.py WORKERS [LIMIT]
Parcel pixels: 10 m pixel centres inside the polygon (tile grid). Clear: SCL in {4, 5}. A parcel-date is observed if
>= 50% of its pixels are clear (as for coffee). Reflectance: DN - 1000 when processing baseline >= 04.00.
Output: data_vine/obs/c<cell>_i<item>.npz with pid, ndvi, clear_frac.
"""
import json, os, sys, time
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_TIMEOUT="60", GDAL_HTTP_CONNECTTIMEOUT="20",
                  GDAL_HTTP_MAX_RETRY="5", GDAL_HTTP_RETRY_DELAY="5", VSI_CACHE="TRUE", GDAL_CACHEMAX="256",
                  GDAL_NUM_THREADS="1")
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np, pandas as pd, planetary_computer as pc, pyproj, rasterio, requests, shapely
from rasterio import features
from rasterio.windows import Window, from_bounds

_req = requests.Session.request
requests.Session.request = lambda self, *a, **k: _req(self, *a, **{"timeout": 30, **k})

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "data_vine"; OUT = D / "obs"; OUT.mkdir(exist_ok=True)   # vineyard copy of pt_fetch.py
L = 5120
workers = int(sys.argv[1]); limit = int(sys.argv[2]) if len(sys.argv) > 2 else None
items = json.load(open(ROOT / "data_pt" / "items_2021_2024.json"))   # shared STAC listing
cells = pd.read_parquet(D / "cells.parquet")
par = pd.read_parquet(D / "parcels.parquet")
jobs = pd.read_parquet(D / "jobs.parquet")
_geom = {}


def cell_pixels(cell, epsg, transform, shape):
    """pid list and flat pixel index lists of the cell's parcels on the window grid (cached per cell and grid)."""
    key = (cell, epsg, tuple(transform)[:6], shape)
    if key in _geom:
        return _geom[key]
    p = par[par.cell == cell]
    g = shapely.from_wkb(p.wkb.values)
    tr = pyproj.Transformer.from_crs("EPSG:3763", f"EPSG:{epsg}", always_xy=True)
    g = shapely.transform(g, lambda c: np.c_[tr.transform(c[:, 0], c[:, 1])])
    lab = features.rasterize(((gg, k + 1) for k, gg in enumerate(g)), out_shape=shape, transform=transform,
                             fill=0, all_touched=False, dtype="int32")
    flat = lab.ravel(); order = np.argsort(flat, kind="stable"); s = flat[order]
    starts = np.searchsorted(s, np.arange(1, len(g) + 2))
    pix = [order[starts[k]:starts[k + 1]] for k in range(len(g))]
    _geom[key] = (p.pid.values, pix)
    return _geom[key]


def run(job):
    out = OUT / f"c{job.cell}_i{job.item}.npz"
    if out.exists():
        return 0
    it = items[job.item]
    c = cells.loc[cells.cell == job.cell].iloc[0]
    x0, y0 = c.cx * L - 100, c.cy * L - 100
    off = 1000.0 if str(it["properties"].get("s2:processing_baseline", "0")) >= "04.00" else 0.0
    arr = {}
    for b in ("B04", "B08", "SCL"):
        with rasterio.open(pc.sign(it["assets"][b]["href"])) as r:
            if b == "B04":
                epsg = r.crs.to_epsg()
                tr = pyproj.Transformer.from_crs("EPSG:3763", f"EPSG:{epsg}", always_xy=True)
                xs, ys = tr.transform([x0, x0 + L + 200, x0 + L + 200, x0], [y0, y0, y0 + L + 200, y0 + L + 200])
                w = from_bounds(min(xs), min(ys), max(xs), max(ys), r.transform).round_offsets().round_lengths()
                w = Window(int(w.col_off) // 2 * 2, int(w.row_off) // 2 * 2, int(w.width) // 2 * 2 + 2, int(w.height) // 2 * 2 + 2)
                wt = r.window_transform(w); shape = (int(w.height), int(w.width))
            if b == "SCL":
                ws = Window(w.col_off // 2, w.row_off // 2, w.width // 2, w.height // 2)
                a = r.read(1, window=ws, boundless=True, fill_value=0)
                arr[b] = np.repeat(np.repeat(a, 2, 0), 2, 1)[:shape[0], :shape[1]]
            else:
                arr[b] = r.read(1, window=w, boundless=True, fill_value=0).astype("f4")
    b4, b8 = arr["B04"] - off, arr["B08"] - off
    with np.errstate(all="ignore"):
        nd = np.where((arr["B04"] > 0) & (arr["B08"] > 0) & (b4 + b8 > 0), (b8 - b4) / (b8 + b4), np.nan).ravel()
    clear = np.isin(arr["SCL"], (4, 5)).ravel()
    pid, pix = cell_pixels(job.cell, epsg, wt, shape)
    v = np.full(len(pid), np.nan, "f4"); f = np.zeros(len(pid), "f4")
    for k, ix in enumerate(pix):
        if len(ix) == 0:
            continue
        ok = clear[ix] & np.isfinite(nd[ix]); f[k] = ok.mean()
        if f[k] >= 0.5:
            v[k] = np.median(nd[ix][ok])
    np.savez_compressed(str(out) + ".part.npz", pid=pid, ndvi=v, clear_frac=f, npx=np.array([len(ix) for ix in pix]))
    os.replace(str(out) + ".part.npz", out)
    return 1


todo = [j for j in jobs.itertuples() if not (OUT / f"c{j.cell}_i{j.item}.npz").exists()]
todo.sort(key=lambda j: (j.cell, j.date))
if limit:
    todo = todo[:limit]
print("todo", len(todo), flush=True)
t0 = time.time(); done = fail = 0
for rnd in range(3):
    failed = []
    with ThreadPoolExecutor(workers) as ex:
        fut = {ex.submit(run, j): j for j in todo}
        for f in as_completed(fut):
            try:
                done += f.result()
            except Exception as e:  # noqa: BLE001
                failed.append(fut[f]); print("fail", fut[f].cell, fut[f].item, repr(e)[:160], flush=True)
            if done and done % 200 == 0:
                print(f"done {done} {done / (time.time() - t0):.2f}/s", flush=True)
    todo = failed
    if not todo:
        break
print("finished", done, "failed", len(todo), f"{time.time() - t0:.0f}s", flush=True)
sys.exit(1 if todo else 0)
