import os
"""Vineyard candidates (PREREGISTRATION_V2.md), adapted from the olive selection of
journals/vlm_alert_triage_26_16/ext_lpis/code/select_parcels.py with the crop name changed.
changed: vineyard 2021 and 2022, another non-ambiguous crop 2023 and 2025. kept: vineyard in all four years.
Every link needs IoU >= 0.8."""
import json
import numpy as np, pandas as pd, pyarrow.parquet as pq, pyproj, shapely

COLS = ["geometry", "hcat:name_en", "metrics:area"]
CROP = "VINEYARD"
PIVOT_OUT = {"NA", "PERMANENT PASTURES", "PASTURE WITH BUSHES", "MIXED PERMANENT CULTURES", CROP,
             "non-grazable shrub area", "Headlands of permanent crops - useful area"}   # ambiguous or administrative
from pathlib import Path
RAW = Path(os.environ.get("LPIS_DIR", "data/external/lpis_portugal"))
OUTF = Path(__file__).resolve().parents[1] / "data_vine" / "candidates.parquet"


def load(y):
    p = str(RAW / f"pt-{y}.parquet")
    crs = pyproj.CRS.from_json_dict(json.loads(pq.ParquetFile(p).schema_arrow.metadata[b"geo"])["columns"]["geometry"]["crs"])
    t = pq.read_table(p, columns=COLS).to_pandas()
    g = shapely.from_wkb(t["geometry"].values)
    if crs.to_epsg() != 3763:
        tr = pyproj.Transformer.from_crs(crs, "EPSG:3763", always_xy=True)
        g = shapely.transform(g, lambda c: np.c_[tr.transform(c[:, 0], c[:, 1])])
    print(y, crs.name, len(t), flush=True)
    return t["hcat:name_en"].fillna("NA").values, g


def link(ga, nb, gb):
    """Crop of the parcel in the other year, for each parcel in ga, or None if no IoU >= 0.8 match."""
    tree = shapely.STRtree(gb)
    ia, ib = tree.query(ga, predicate="intersects")
    x, y = ga[ia], gb[ib]
    ok = shapely.is_valid(x) & shapely.is_valid(y)
    ia, ib, x, y = ia[ok], ib[ok], x[ok], y[ok]
    i = shapely.area(shapely.intersection(x, y))
    k = i / (shapely.area(x) + shapely.area(y) - i) >= .8
    out = np.full(len(ga), None, dtype=object)
    out[ia[k]] = nb[ib[k]]                       # IoU >= 0.8 admits at most one partner in a planar layer
    return out


n22, g22 = load(2022)
area = shapely.area(g22)
m = (n22 == CROP) & (area >= 2000)
g = g22[m]; a = area[m]; del n22, g22, area
c = {}
for y in (2021, 2023, 2025):
    n, gy = load(y)
    c[y] = link(g, n, gy)
    del n, gy
olive = lambda v: v == CROP
kept = olive(c[2021]) & olive(c[2023]) & olive(c[2025])
changed = olive(c[2021]) & np.array([v is not None and v not in PIVOT_OUT for v in c[2023]]) & np.array([v is not None and v not in PIVOT_OUT for v in c[2025]])
print(CROP, "2022", len(g), "kept", kept.sum(), "changed", changed.sum())
print(pd.Series(c[2023][changed]).value_counts().head(14).to_string())
print("changed 2025:", pd.Series(c[2025][changed]).value_counts().head(8).to_string())
p = shapely.point_on_surface(g)
d = pd.DataFrame(dict(x=shapely.get_x(p), y=shapely.get_y(p), area=a, y2023=c[2023], y2025=c[2025], kept=kept, changed=changed, wkb=shapely.to_wkb(g)))
d[kept | changed].to_parquet(OUTF)
print("clusters 20 km:", d[changed].groupby([(d.x // 20000), (d.y // 20000)]).size().sort_values(ascending=False).head(10).tolist(), d[changed].groupby([(d.x // 20000), (d.y // 20000)]).ngroups)
