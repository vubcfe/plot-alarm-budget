"""Descriptive (no outcome): share of olive images processed with Sentinel-2 baseline >= 04.00 per year. Writes
results/pt_baselines.json."""
import json, os
import pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), "..")
j = pd.read_parquet(os.path.join(ROOT, "data_pt", "jobs.parquet"))
j["year"] = j["date"].astype(str).str[:4]; j["new"] = j["baseline"].astype(str) >= "04.00"
out = {y: dict(images=int(len(g)), share_ge_0400=round(float(g["new"].mean()), 4)) for y, g in j.groupby("year")}
json.dump(out, open(os.path.join(ROOT, "results", "pt_baselines.json"), "w"), indent=1); print(out)
