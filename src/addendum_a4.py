"""Addendum A4 (exploratory on coffee and olives; plan in PREREG_ADDENDUM_A4.md). Writes results/addendum_a4.json."""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from main import load_coffee, load_pt, CoffeeBoot, ClusterBoot, inject, REPS, ROOT  # noqa: E402
from monitors import drop_cusum, robust_z, capped  # noqa: E402
from rules_extra import per_date_conformal, neighbour_quantile, mondrian_groups  # noqa: E402

R = os.path.join(ROOT, "results"); t0_ = time.time(); ALPHA = 0.10


def rules(y, site, area, hist, mon):
    M, valid = drop_cusum(y, site, hist, mon); Z = robust_z(M, site, valid)
    grp, terc, cuts = mondrian_groups(site, area, valid)
    out = {"K4": capped(Z, site, valid, ALPHA, 6.0, schedule="linear"),
           "PD": per_date_conformal(M, site, valid, ALPHA),
           "NQ": neighbour_quantile(y, site, valid, mon),
           "K4_Mondrian": capped(Z, grp, valid, ALPHA, 6.0, schedule="linear")}
    return out, valid, terc


res = {}
# ------------------------------------------------ coffee
C = load_coffee(); bt = CoffeeBoot(C); site = C["site"]; area = C["area"]; W = C["W"]
days = np.array([(d - C["dates"][0]).days for d in C["dates"]])
res["coffee"] = {}
for S, ss in C["seasons"].items():
    hist, mon, E = ss["hist"], ss["mon"], ss["E"]
    out, valid, terc = rules(C["y"], site, area, hist, mon)
    r = {}
    for k, (a, w) in out.items():
        r[k] = {"FA_w": bt.fa(a), "FA_w_97.5": bt.fa(a, 1.25, 98.75), "hits": int((a & E).sum()), "events": int(E.sum()),
                "alarms": int((a & valid).sum())}
    a = out["K4_Mondrian"][0]
    r["K4_Mondrian"]["terciles"] = {str(t): f"{int((a & C['V'] & (terc == t)).sum())}/{int((C['V'] & (terc == t)).sum())}" for t in range(3)}
    res["coffee"][S] = r
print(f"[{time.time() - t0_:.0f}s] coffee", json.dumps({S: {k: (v['FA_w']['est'], v['hits']) for k, v in r_.items()} for S, r_ in res['coffee'].items()}), flush=True)

# ------------------------------------------------ olives
P = load_pt(); y, cell, hist, mon = P["y"], P["cell"], P["hist"], P["mon"]
out, valid, terc = rules(y, cell, P["area"], hist, mon)
V = P["kept"] & valid; E = P["changed"] & valid; cb = ClusterBoot(cell)
r = {}
for k, (a, w) in out.items():
    r[k] = {"FA": cb.rate(a, V), "FA_97.5": cb.rate(a, V, 1.25, 98.75), "recall": cb.rate(a, E), "alarms": int((a & valid).sum()),
            "on_changes": int((a & E).sum())}
a = out["K4_Mondrian"][0]
r["K4_Mondrian"]["terciles"] = {str(t): cb.rate(a, V & (terc == t)) for t in range(3)}
r["K4"]["terciles"] = {str(t): cb.rate(out["K4"][0], V & (terc == t)) for t in range(3)}
res["olive"] = r
print(f"[{time.time() - t0_:.0f}s] olive", json.dumps({k: (v['FA']['est'], v['recall']['est']) for k, v in r.items()}), flush=True)

# ------------------------------------------------ injected steps of 0.15
inj = {}
for which in ("coffee", "olive"):
    acc = {k: [] for k in ("K4", "PD", "NQ", "K4_Mondrian")}; fa = {k: [] for k in acc}
    if which == "coffee":
        seasons = [(S, s_["hist"], s_["mon"]) for S, s_ in C["seasons"].items()]; yy, ss_, ar, Wt = C["y"], site, area, W
        dd = days
    else:
        seasons = [("PT", hist, mon)]; yy, ss_, ar, Wt = y, cell, P["area"], np.ones(len(y))
        dd = np.array([(d - P["mid"][0]).days for d in P["mid"]])
    for S, h_, m_ in seasons:
        if which == "coffee":
            v0 = np.load(os.path.join(R, f"main_coffee_{S}_scores.npz"))["valid"]; carriers = C["carriers"] & v0; ref_mask = C["V"]
        else:
            v0 = valid; carriers = P["kept"] & v0; ref_mask = P["kept"]
        for rr in range(REPS):
            rng = np.random.default_rng(rr)
            yi, inj_, t0 = inject(yy, carriers, ss_, m_, rng, 0.15, "step", dd[m_])
            o, vi, _ = rules(yi, ss_, ar, h_, m_)
            ref = ref_mask & vi & ~inj_; ii = np.where(inj_)[0]
            for k, (a, w) in o.items():
                acc[k] += (a[ii] & (w[ii] >= t0[ii])).tolist()
                fa[k].append(float((Wt[ref] * a[ref]).sum() / Wt[ref].sum()))
        print(f"[{time.time() - t0_:.0f}s] inject {which} {S}", flush=True)
    inj[which] = {k: dict(power=float(np.mean(acc[k])), FA_mean=float(np.mean(fa[k]))) for k in acc}
    print(which, inj[which], flush=True)
res["injection_step_0.15"] = inj
json.dump(res, open(os.path.join(R, "addendum_a4.json"), "w"), indent=1, default=float)
print("done", flush=True)
