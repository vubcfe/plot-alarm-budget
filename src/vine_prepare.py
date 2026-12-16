"""Vineyard confirmatory set (PREREGISTRATION_V2.md), same steps as src/pt_prepare.py for olives: cells, parcels, tile and dates per cell, from metadata only (no imagery read).

Universe: candidates.parquet of journals/vlm_alert_triage_26_16/ext_lpis (olive 2022 >= 0.2 ha; kept / changed from
LPIS declarations 2021, 2022, 2023, 2025, IoU >= 0.8 links). Cells: 5.12 km in EPSG:3763 with >= 1 changed and >= 30
parcels. Tile: the MGRS tile whose footprint holds the cell box with most usable dates. Dates: per tile, the
lowest-cloud usable item in each half month of 2021-2023 (usable: cloud < 70%, nodata < 50%).
"""
import json
from pathlib import Path
import numpy as np, pandas as pd, pyproj, shapely

ROOT = Path(__file__).resolve().parents[1]
CAND = ROOT / "data_vine" / "candidates.parquet"; OUT = ROOT / "data_vine"
L = 5120
d = pd.read_parquet(CAND)
d["cx"], d["cy"] = (d.x // L).astype(int), (d.y // L).astype(int)
g = d.groupby(["cx", "cy"]).agg(n=("kept", "size"), c=("changed", "sum")).reset_index()
cells = g[(g.c > 0) & (g.n >= 30)].reset_index(drop=True)
print("eligible cells", len(cells), flush=True)
if len(cells) > 200:                                   # PREREGISTRATION_V2: at most 200 cells, drawn at random (seed 0)
    cells = cells.sample(200, random_state=0).sort_values(["cx", "cy"]).reset_index(drop=True)
cells["cell"] = np.arange(len(cells))
items = json.load(open(ROOT / "data_pt" / "items_2021_2024.json"))   # STAC items already listed for mainland Portugal
meta = pd.DataFrame([dict(i=n, tile=x["properties"]["s2:mgrs_tile"], date=x["properties"]["datetime"][:10],
                          cloud=x["properties"]["eo:cloud_cover"], nodata=x["properties"]["s2:nodata_pixel_percentage"],
                          baseline=x["properties"].get("s2:processing_baseline", "")) for n, x in enumerate(items)])
meta = meta[(meta.date < "2024-01-01") & (meta.nodata < 50) & (meta.cloud < 70)]
tr = pyproj.Transformer.from_crs("EPSG:3763", "EPSG:4326", always_xy=True)
boxes = []
for r in cells.itertuples():
    x0, y0 = r.cx * L - 100, r.cy * L - 100            # 100 m margin
    xs, ys = tr.transform([x0, x0 + L + 200, x0 + L + 200, x0], [y0, y0, y0 + L + 200, y0 + L + 200])
    boxes.append(shapely.Polygon(zip(xs, ys)))
boxes = np.array(boxes)
foot = {}
for it in items:
    t = it["properties"]["s2:mgrs_tile"]
    foot.setdefault(t, []).append((it["properties"]["datetime"][:10], shapely.geometry.shape(it["geometry"])))
best_tile, best_n = [], []
cnt_tiles = meta.groupby("tile").i.apply(list).to_dict()
for k, b in enumerate(boxes):
    best = (None, -1)
    for t, idx in cnt_tiles.items():
        n = sum(shapely.contains(shapely.geometry.shape(items[i]["geometry"]), b) for i in idx)
        if n > best[1]:
            best = (t, n)
    best_tile.append(best[0]); best_n.append(best[1])
cells["tile"], cells["n_items"] = best_tile, best_n
jobs = []
for r in cells.itertuples():
    m = meta[meta.tile == r.tile].copy()
    m = m[[bool(shapely.contains(shapely.geometry.shape(items[i]["geometry"]), boxes[r.cell])) for i in m.i]]
    m["half"] = m.date.str[:4] + "-" + ((m.date.str[5:7].astype(int) - 1) * 2 + (m.date.str[8:10].astype(int) > 15)).astype(str).str.zfill(2)
    q = m.sort_values(["cloud", "date"]).groupby("half").head(1).sort_values("date")
    for x in q.itertuples():
        jobs.append(dict(cell=int(r.cell), item=int(x.i), date=x.date, cloud=float(x.cloud), baseline=x.baseline))
jobs = pd.DataFrame(jobs)
par = d.merge(cells[["cx", "cy", "cell"]], on=["cx", "cy"])
par = par.sample(frac=1, random_state=0).reset_index(drop=True)          # order must not encode the label
par["pid"] = np.arange(len(par))
print("cells", len(cells), "n_items min/median", cells.n_items.min(), cells.n_items.median(), "parcels", len(par),
      "kept", int(par.kept.sum()), "changed", int(par.changed.sum()), "jobs", len(jobs), flush=True)
par.to_parquet(OUT / "parcels.parquet")
cells.to_parquet(OUT / "cells.parquet")
jobs.to_parquet(OUT / "jobs.parquet")
print("cells", len(cells), "parcels", len(par), "changed", int(par.changed.sum()), "kept", int(par.kept.sum()))
print("dates per cell", jobs.groupby("cell").size().describe().round(1).to_dict())
print("tiles", cells.tile.nunique(), "jobs", len(jobs))
