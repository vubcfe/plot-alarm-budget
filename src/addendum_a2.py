"""Addendum A2 (exploratory; plan in PREREG_ADDENDUM_A2.md): site-clustered bootstrap of coffee false-alarm rates."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from main import load_coffee, ROOT  # noqa: E402

R = os.path.join(ROOT, "results")
C = load_coffee(); V = C["V"]; W = C["W"]; site = C["site"]
pp = np.load(os.path.join(R, "pilot_plots.npz"))
sites = np.unique(site); rng = np.random.default_rng(0)
draws = rng.integers(0, len(sites), size=(5000, len(sites)))
out = {}
for S in ("S24", "S25"):
    sc = np.load(os.path.join(R, f"main_coffee_{S}_scores.npz"))
    chk = (sc["score_cusum"] >= 1)
    assert (chk == pp[f"{S}__cusum"].astype(bool)).all(), "nominal CuSum alarms do not match the pilot"
    al = {"cusum": pp[f"{S}__cusum"], "mosum": pp[f"{S}__mosum"], "cusum_norm": sc["score_cusum_norm"] >= 1,
          "mosum_norm": sc["score_mosum_norm"] >= 1, "K0@0.1": pp[f"{S}__K0@0.1"], "K4@0.1": pp[f"{S}__K4@0.1"]}
    num = {k: np.array([(W * a * V)[site == s].sum() for s in sites]) for k, a in al.items()}
    den = np.array([(W * V)[site == s].sum() for s in sites])
    cnt = np.stack([np.bincount(d, minlength=len(sites)) for d in draws])
    out[S] = {}
    for k in al:
        est = num[k].sum() / den.sum(); bs = (cnt @ num[k]) / (cnt @ den)
        out[S][k] = dict(est=round(float(est), 4), lo=round(float(np.percentile(bs, 2.5)), 4), hi=round(float(np.percentile(bs, 97.5)), 4),
                         lo975=round(float(np.percentile(bs, 1.25)), 4))  # one-sided 97.5% as in the H2 criterion (D7)
json.dump(out, open(os.path.join(R, "addendum_a2.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
