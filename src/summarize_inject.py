"""Summaries of the injection study (PREREGISTRATION.md section 3, H4). Usage: summarize_inject.py coffee|pt"""
import json, os, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = ("cusum", "mosum", "ewma", "ccdc", "iqr")
which = sys.argv[1]
rows = json.load(open(os.path.join(ROOT, "results", f"inject_{which}.json")))["rows"]
meths = ["K4", "K0"] + list(BASE)


def pooled(sel, key):
    k = sum(sum(r[f"{key}"]) for r in sel); n = sum(len(r[f"{key}"]) for r in sel)
    return k / n if n else None


def site_counts(sel, key):
    """Per site: detections and injected count, pooled over the selected rows."""
    d = {}
    for r in sel:
        for s, v in zip(r["site_inj"], r[key]):
            a = d.setdefault(s, [0, 0]); a[0] += v; a[1] += 1
    return d


def boot_diff(sel, k1, k2, B=5000, seed=0):
    c1, c2 = site_counts(sel, k1), site_counts(sel, k2)
    sites = sorted(c1)
    x1 = np.array([c1[s][0] for s in sites], float); x2 = np.array([c2[s][0] for s in sites], float)
    n = np.array([c1[s][1] for s in sites], float)
    rng = np.random.default_rng(seed); draw = rng.integers(0, len(sites), (B, len(sites)))
    mult = np.stack([np.bincount(d, minlength=len(sites)) for d in draw])
    bs = (mult @ (x1 - x2)) / (mult @ n)
    return dict(est=round(float((x1.sum() - x2.sum()) / n.sum()), 4), lo=round(float(np.percentile(bs, 2.5)), 4),
                hi=round(float(np.percentile(bs, 97.5)), 4), n_sites=len(sites))


out = {"curves": {}}
for shape in ("step", "ramp"):
    for delta in sorted({r["delta"] for r in rows}):
        sel = [r for r in rows if r["shape"] == shape and r["delta"] == delta and r["rate"] == 0.05]
        if not sel:
            continue
        e = {"n_injected": sum(r["n_inj"] for r in sel), "FA_K4_mean": round(float(np.mean([r["FA_K4"] for r in sel])), 4),
             "FA_K0_mean": round(float(np.mean([r["FA_K0"] for r in sel])), 4)}
        e["power"] = {m: round(pooled(sel, f"det_{m}"), 4) for m in meths}
        e["power_nominal"] = {m: round(pooled(sel, f"detnom_{m}"), 4) for m in BASE}
        if "detup_cusum" in sel[0]:
            e["power_oracle_upper"] = {m: round(pooled(sel, f"detup_{m}"), 4) for m in BASE}
        e["delay_median_days"] = {m: (int(np.median(sum((r[f"delay_{m}"] for r in sel), []))) if sum(len(r[f"delay_{m}"]) for r in sel) else None)
                                  for m in ["K4"] + list(BASE)}
        out["curves"][f"{shape}_{delta}"] = e
sel = [r for r in rows if r["shape"] == "step" and r["delta"] == 0.15 and r["rate"] == 0.05]
best = max(BASE, key=lambda m: pooled(sel, f"det_{m}"))
H4 = boot_diff(sel, "det_K4", f"det_{best}")
out["H4"] = {"best_oracle": best, "diff": H4, "pass": H4["lo"] > -0.10}
sel10 = [r for r in rows if r["rate"] == 0.10]
if sel10:
    out["rate10_step_0.15"] = {"power": {m: round(pooled(sel10, f"det_{m}"), 4) for m in meths},
                               "FA_K4_mean": round(float(np.mean([r["FA_K4"] for r in sel10])), 4)}
json.dump(out, open(os.path.join(ROOT, "results", f"inject_{which}_summary.json"), "w"), indent=1)
print(json.dumps(out["H4"], indent=1))
for k, e in out["curves"].items():
    print(k, "FA_K4", e["FA_K4_mean"], {m: e["power"][m] for m in meths}, "nom", e["power_nominal"], "delay", e["delay_median_days"])
