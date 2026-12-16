"""Confirmatory vineyard study (PREREGISTRATION_V2.md). Reuses the olive code paths of main.py; the A4 rules come from
rules_extra.py. Writes results/vine_main.json, results/vine_inject.json and results/vine_scores.npz."""
import datetime as dt, json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from main import (kfam, baselines, pt_groups, nrt_grouped, oracle_threshold, ClusterBoot, inject, slot_mid, sha, BASE, REPS,  # noqa: E402
                  ROOT)
from monitors import drop_cusum, robust_z, capped  # noqa: E402
from rules_extra import per_date_conformal, neighbour_quantile, mondrian_groups  # noqa: E402

R = os.path.join(ROOT, "results"); ALPHA = 0.10; SIGNED = ("cusum", "mosum", "ewma"); t_start = time.time()


def log(*a):
    print(f"[{time.time() - t_start:.0f}s]", *a, flush=True)


def load_vine():
    z = np.load(os.path.join(R, "vine_series.npz"))
    sd = z["slot_date"]
    cdates = [[dt.date.fromisoformat(s) if s else slot_mid(k) for k, s in enumerate(row)] for row in sd]
    return dict(y=z["ndvi"].astype("f8"), cell=z["cell"], kept=z["kept"].astype(bool), changed=z["changed"].astype(bool),
                area=z["area"], y2023=z["y2023"], cdates=cdates, hist=np.arange(24), mon=np.arange(24, 72),
                mid=[slot_mid(k) for k in range(72)])


def mh_or(alarm, g1, g0, strata):
    num = den = sPR = sPSQR = sQS = 0.0
    for s in np.unique(strata):
        m = strata == s
        a = int((alarm & g1 & m).sum()); b = int((~alarm & g1 & m).sum()); c = int((alarm & g0 & m).sum()); d = int((~alarm & g0 & m).sum())
        n = a + b + c + d
        if n == 0 or a + b == 0 or c + d == 0:
            continue
        Rk, Sk = a * d / n, b * c / n; P_, Q_ = (a + d) / n, (b + c) / n
        num += Rk; den += Sk; sPR += P_ * Rk; sPSQR += P_ * Sk + Q_ * Rk; sQS += Q_ * Sk
    var = sPR / (2 * num ** 2) + sPSQR / (2 * num * den) + sQS / (2 * den ** 2)
    orr = num / den; se = np.sqrt(var)
    return dict(OR=round(orr, 3), lo=round(orr * np.exp(-1.96 * se), 3), hi=round(orr * np.exp(1.96 * se), 3),
                rate1=round(float((alarm & g1).sum() / g1.sum()), 4), rate0=round(float((alarm & g0).sum() / g0.sum()), 4))


def boot_diff(sites_inj, d1, d2, B=5000, seed=0):
    sites = np.unique(sites_inj); ix = np.searchsorted(sites, sites_inj)
    x1 = np.bincount(ix, weights=d1, minlength=len(sites)); x2 = np.bincount(ix, weights=d2, minlength=len(sites))
    n = np.bincount(ix, minlength=len(sites)).astype(float)
    rng = np.random.default_rng(seed); draw = rng.integers(0, len(sites), (B, len(sites)))
    mult = np.stack([np.bincount(d, minlength=len(sites)) for d in draw])
    bs = (mult @ (x1 - x2)) / (mult @ n)
    return dict(est=round(float((x1.sum() - x2.sum()) / n.sum()), 4), lo=round(float(np.percentile(bs, 2.5)), 4),
                hi=round(float(np.percentile(bs, 97.5)), 4), n_sites=int(len(sites)))


P = load_vine(); y, cell, hist, mon = P["y"], P["cell"], P["hist"], P["mon"]
cps = [2 * m + 1 for m in range(24)]
M, valid, out, when, p0 = kfam(y, cell, hist, mon, cps)
Z = robust_z(M, cell, valid)
groups = pt_groups(P)
bo, bw, bs = baselines(y, groups, hist, mon, cell)
out.update(bo); when.update(bw)
out["PD"], when["PD"] = per_date_conformal(M, cell, valid, ALPHA)
out["NQ"], when["NQ"] = neighbour_quantile(y, cell, valid, mon)
grp, terc, cuts = mondrian_groups(cell, P["area"], valid)
out["K4_Mondrian"], when["K4_Mondrian"] = capped(Z, grp, valid, ALPHA, 6.0, schedule="linear")
V = P["kept"] & valid; E = P["changed"] & valid
pi = float(E.sum() / valid.sum()); bound = ALPHA / (1 - pi)
cb = ClusterBoot(cell); w1 = np.ones(len(y))
Rm = {}
for k, a in out.items():
    a = np.asarray(a, bool)
    Rm[k] = {"FA": cb.rate(a, V), "FA_97.5": cb.rate(a, V, 1.25, 98.75), "recall": cb.rate(a, E), "alarms": int((a & valid).sum()),
             "on_changes": int((a & E).sum())}
log("real data rules done")
tgt = Rm["K4@0.1"]["FA"]["est"]
orc = {}
scores = {nm: bs[nm] for nm in BASE}
r_, sg_, ok_ = None, None, None
drop = {}
for nm in SIGNED:
    rr, sg, ok = nrt_grouped(nm, y, groups, hist, mon, trend=False)
    drop[nm] = np.where(ok, np.where(sg < 0, rr, 0.0).max(1), 0.0)
cand = {**{nm: scores[nm] for nm in BASE}, **{f"{nm}_drop": drop[nm] for nm in SIGNED},
        "M": np.where(valid, M.max(1), -np.inf), "Z": np.where(valid, Z.max(1), -np.inf)}
for nm, sc in cand.items():
    c = oracle_threshold(sc, V, w1, tgt); a = sc >= c
    orc[nm] = {"threshold": float(c), "FA": cb.rate(a, V), "recall": cb.rate(a, E), "alarms": int((a & valid).sum()), "on_changes": int((a & E).sum())}
    out[f"oracle_{nm}"] = a
best = max(BASE, key=lambda nm: orc[nm]["recall"]["est"])
V4 = cb.diff(out["K4@0.1"], out[f"oracle_{best}"], E)
V6 = mh_or(np.asarray(out["K4@0.1"], bool), V & (terc == 0), V & (terc == 2), cell)
nb = np.bincount(cell[valid]); site_b = []
for s in np.unique(cell[valid]):
    n = int(((cell == s) & valid).sum()); nc = int(((cell == s) & E).sum()); site_b.append(np.floor(ALPHA * n) / (n - nc))
crops = {}
for c in np.unique(P["y2023"][E]):
    m = E & (P["y2023"] == c)
    if m.sum() >= 8:
        crops[str(c)] = {"n": int(m.sum()), "K4@0.1": int((out["K4@0.1"] & m).sum())}
crit = {"V1": any(Rm[m]["FA_97.5"]["lo"] > 0.10 for m in ("cusum", "mosum")),
        "V2": Rm["PD"]["FA_97.5"]["lo"] > bound, "V3": Rm["NQ"]["FA_97.5"]["lo"] > bound,
        "V4": V4["lo"] > -0.10, "V4_best_oracle": best, "V4_diff": V4,
        "V6": (V6["lo"] >= 0.67) and (V6["hi"] <= 1.5), "V6_MH": V6}
res = {"n_valid": int(valid.sum()), "n_V": int(V.sum()), "n_E": int(E.sum()), "n_cells": int(len(np.unique(cell))),
       "pi_hat": round(pi, 5), "bound": round(bound, 4), "max_share": round(float(np.floor(ALPHA * nb[nb > 0]).sum() / V.sum()), 4),
       "site_bounds": dict(min=float(min(site_b)), median=float(np.median(site_b)), max=float(max(site_b))),
       "methods": Rm, "oracle_at_K4": orc, "mondrian_terciles": {str(t): cb.rate(np.asarray(out["K4_Mondrian"], bool), V & (terc == t)) for t in range(3)},
       "K4_terciles": {str(t): cb.rate(np.asarray(out["K4@0.1"], bool), V & (terc == t)) for t in range(3)},
       "recall_by_crop": crops, "criteria": crit,
       "code_sha256": {f: sha(f"src/{f}") for f in ("monitors.py", "main.py", "rules_extra.py", "main_vine.py")}}
json.dump(res, open(os.path.join(R, "vine_main.json"), "w"), indent=1, default=float)
np.savez_compressed(os.path.join(R, "vine_scores.npz"), **{f"alarm_{k}": np.asarray(v, bool) for k, v in out.items()}, valid=valid)
log("main", json.dumps(crit, default=str))

# ------------------------------------------------------------- injection
days = np.array([(d - P["mid"][0]).days for d in P["mid"]])
carriers = P["kept"] & valid
inj_out = {}
for shape in ("step", "ramp"):
    acc = {}; fa = {"K4": []}; sites_all = []
    for r in range(REPS):
        rng = np.random.default_rng(r)
        yi, inj, t0 = inject(y, carriers, cell, mon, rng, 0.15, shape, days[mon])
        Mi, vi = drop_cusum(yi, cell, hist, mon); Zi = robust_z(Mi, cell, vi)
        a4, w4 = capped(Zi, cell, vi, ALPHA, 6.0, schedule="linear")
        ref = P["kept"] & vi & ~inj; ii = np.where(inj)[0]; sites_all += cell[ii].tolist()
        fa4 = float(a4[ref].mean()); fa["K4"].append(fa4)
        det = {"K4": a4[ii] & (w4[ii] >= t0[ii])}
        pdA, pdW = per_date_conformal(Mi, cell, vi, ALPHA); det["PD"] = pdA[ii] & (pdW[ii] >= t0[ii])
        nqA, nqW = neighbour_quantile(yi, cell, vi, mon); det["NQ"] = nqA[ii] & (nqW[ii] >= t0[ii])
        mA, mW = capped(Zi, grp, vi, ALPHA, 6.0, schedule="linear"); det["K4_Mondrian"] = mA[ii] & (mW[ii] >= t0[ii])
        for nm, X in (("M_oracle", Mi), ("Z_oracle", Zi)):
            c = oracle_threshold(np.where(vi, X.max(1), -np.inf), ref, w1, fa4)
            det[nm] = np.array([X[i, t0[i]:].max() >= c and (X[i, :t0[i]].max() if t0[i] > 0 else -np.inf) < c and vi[i] for i in ii])
        for nm in BASE:
            rr, sg, ok = nrt_grouped(nm, yi, groups, hist, mon, rows=inj, trend=False)
            for var, X, base_sc in ((nm, rr, scores[nm]), (f"{nm}_drop", np.where(sg < 0, rr, 0.0), drop.get(nm))):
                if base_sc is None:
                    continue
                c = oracle_threshold(base_sc, ref, w1, fa4)
                pre = np.array([X[i, :t0[i]].max() if t0[i] > 0 else 0.0 for i in ii]); post = np.array([X[i, t0[i]:].max() for i in ii])
                det[f"oracle_{var}"] = (post >= c) & (pre < c) & ok[ii]
        for k, v in det.items():
            acc.setdefault(k, []).extend(np.asarray(v, float).tolist())
        if r % 5 == 4:
            log(shape, "draw", r)
    sites_all = np.array(sites_all)
    pw = {k: float(np.mean(v)) for k, v in acc.items()}
    best_i = max(BASE, key=lambda nm: pw[f"oracle_{nm}"])
    inj_out[shape] = {"power": pw, "FA_K4_mean": float(np.mean(fa["K4"])), "n_injected": len(sites_all), "best_oracle": best_i,
                      "diff_vs_best": boot_diff(sites_all, np.array(acc["K4"]), np.array(acc[f"oracle_{best_i}"]))}
    log(shape, json.dumps(inj_out[shape]["power"]))
res["injection"] = inj_out
res["criteria"]["V5"] = inj_out["step"]["diff_vs_best"]["lo"] > -0.10
res["criteria"]["V5_diff"] = inj_out["step"]["diff_vs_best"]; res["criteria"]["V5_best_oracle"] = inj_out["step"]["best_oracle"]
res["runtime_s"] = round(time.time() - t_start, 1)
json.dump(res, open(os.path.join(R, "vine_main.json"), "w"), indent=1, default=float)
log("done", json.dumps(res["criteria"], default=str))
