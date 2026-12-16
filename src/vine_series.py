"""Assemble PT-olive series on a half-month slot grid (2021-01a ... 2023-12b, 72 slots).

Output results/pt_series.npz: ndvi (N, 72) with NaN when unobserved, slot_date (n_cells, 72) ISO date or '' when the
cell has no item in the slot, cell, kept, changed, area, y2023, pid, npx.
"""
import glob, os
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "data_vine"   # vineyard copy of pt_series.py
par = pd.read_parquet(D / "parcels.parquet", columns=["pid", "cell", "kept", "changed", "area", "y2023"]).sort_values("pid")
jobs = pd.read_parquet(D / "jobs.parquet")
ncell = int(par.cell.max()) + 1
N = len(par); K = 72
slot = lambda s: (int(s[:4]) - 2021) * 24 + (int(s[5:7]) - 1) * 2 + (int(s[8:10]) > 15)
ndvi = np.full((N, K), np.nan, "f4"); npx = np.zeros(N, int)
sd = np.full((ncell, K), "", dtype="<U10")
missing = 0
for j in jobs.itertuples():
    f = D / "obs" / f"c{j.cell}_i{j.item}.npz"
    if not f.exists():
        missing += 1; continue
    z = np.load(f); k = slot(j.date)
    sd[j.cell, k] = j.date
    ndvi[z["pid"], k] = z["ndvi"]; npx[z["pid"]] = z["npx"]
print("missing jobs", missing)
np.savez_compressed(ROOT / "results" / "vine_series.npz", ndvi=ndvi, slot_date=sd, cell=par.cell.values,
                    kept=par.kept.values, changed=par.changed.values, area=par.area.values,
                    y2023=np.array(par.y2023.astype(str).tolist(), dtype="U"), pid=par.pid.values, npx=npx)
print("N", N, "observed frac", np.isfinite(ndvi).mean().round(3))
