"""Pilot of IDEA_A, implementing ideation/PREREG_PILOT.md (frozen 2026-12-15 23:22:34 +07).

Output: results/pilot.json (summary, criteria P1-P3) and results/pilot_plots.npz (per-plot alarms).
"""
import datetime as dt, hashlib, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from monitors import drop_cusum, k0, k1, k2, capped, robust_z, dry_rule, run_nrt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
z = np.load(os.path.join(ROOT, "results", "series.npz"))
dates = [dt.date.fromisoformat(s) for s in z["dates"]]
yr = np.array([d.year for d in dates]); mo = np.array([d.month for d in dates])
obs = z["clear"] >= 0.5
SER = {"ndvi": np.where(obs, z["ndvi"], np.nan), "ndmi": np.where(obs, z["ndmi"], np.nan),
       "ndvi_in": np.where(obs, z["ndvi_in"], np.nan)}
site = z["site"]; review = z["review"]; sample = z["sample"]; N = len(site)

V = review == "stable_coffee"
W = np.where(sample == "control", 898 / 100, 1.0)
EV = {"S24": np.isin(review, ["lost_from_2024", "temporary_2024"]), "S25": review == "lost_from_2025"}
E24b = review == "replanted_2023_2024"
dec = ~np.isin(review, ["", "unclear", "not_reviewed"])
pi_hat = float((W[dec] * (review[dec] != "stable_coffee")).sum() / W[dec].sum())
SEASON = {"S24": (2023, 2024), "S25": (2024, 2025)}
rng = np.random.default_rng(0)
iS, iC = np.where(V & (sample == "screened"))[0], np.where(V & (sample == "control"))[0]
BOOT = [(rng.choice(iS, len(iS)), rng.choice(iC, len(iC))) for _ in range(5000)]


def wfa(a):
    """Weighted false-alarm rate on V with stratified bootstrap CI."""
    est = (W[V] * a[V]).sum() / W[V].sum()
    bs = []
    for s, c in BOOT:
        idx = np.concatenate([s, c]); bs.append((W[idx] * a[idx]).sum() / W[idx].sum())
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return dict(est=round(float(est), 4), lo=round(float(lo), 4), hi=round(float(hi), 4),
                screened=f"{int(a[iS].sum())}/{len(iS)}", screened_wilson=wilson(int(a[iS].sum()), len(iS)),
                control=f"{int(a[iC].sum())}/{len(iC)}", control_wilson=wilson(int(a[iC].sum()), len(iC)))


def wilson(k, n):
    if n == 0:
        return [None, None]
    p = k / n; zq = 1.96; d = 1 + zq**2 / n; c = p + zq**2 / (2 * n); r = zq * np.sqrt(p * (1 - p) / n + zq**2 / (4 * n**2))
    return [round((c - r) / d, 4), round((c + r) / d, 4)]


def run_season(S, ser="ndvi"):
    y = SER[ser]; h0, m0 = SEASON[S]
    hist, mon = np.where(yr == h0)[0], np.where(yr == m0)[0]
    M, valid = drop_cusum(y, site, hist, mon)
    cps = [int(np.where(mo[mon] == k)[0][-1]) for k in range(1, 13) if (mo[mon] == k).any()]
    out, when = {}, {}
    for a in (0.05, 0.10):
        out[f"K0@{a}"], _ = k0(M, site, valid, a); when[f"K0@{a}"] = np.where(out[f"K0@{a}"], len(mon) - 1, -1)
        Z = robust_z(M, site, valid)
        out[f"K4@{a}"], when[f"K4@{a}"] = capped(Z, site, valid, a, 6.0, schedule="linear")
        out[f"K4b@{a}"], when[f"K4b@{a}"] = capped(M, site, valid, a, 5.0, schedule="linear")
        out[f"K2@{a}"], when[f"K2@{a}"] = k2(M, site, valid, a, cps)
    return M, valid, hist, mon, out, when


res = {"prereg_sha256": open(os.path.join(ROOT, "ideation", "PREREG_PILOT.sha256")).read().split()[0],
       "code_sha256": {f: hashlib.sha256(open(os.path.join(ROOT, "src", f), "rb").read()).hexdigest() for f in ("monitors.py", "pilot.py")},
       "pi_hat": round(pi_hat, 4), "n_V": int(V.sum()), "n_V_screened": len(iS), "n_V_control": len(iC),
       "n_events": {k: int(v.sum()) for k, v in EV.items()}, "seasons": {}}
plots = {}
Mprev = None
for S in ("S24", "S25"):
    M, valid, hist, mon, out, when = run_season(S)
    if S == "S25":
        for a in (0.05, 0.10):
            out[f"K1@{a}"], when[f"K1@{a}"] = k1(Mprev[:, -1], site, valid_prev, M, site, valid, a)
    Mprev, valid_prev = M, valid
    out["dry_rule"] = dry_rule(SER["ndvi"], dates, SEASON[S][1], SEASON[S][0])
    when["dry_rule"] = np.where(out["dry_rule"], len(mon) - 1, -1)
    ratios = {}
    for nm in ("cusum", "mosum", "ewma", "ccdc", "iqr"):
        r, sg, ok = run_nrt(nm, SER["ndvi"], dates, hist, mon, trend=False)
        hit = r >= 1
        out[nm] = hit.any(1) & ok
        first = np.where(out[nm], hit.argmax(1), -1); when[nm] = first
        neg = np.array([sg[i, first[i]] < 0 if first[i] >= 0 else False for i in range(N)])
        out[nm + "_drop"] = out[nm] & neg
        when[nm + "_drop"] = np.where(out[nm + "_drop"], first, -1)
        ratios[nm] = np.where(ok, r.max(1), 0.0)
        res.setdefault("nrt_fitted", {})[f"{S}_{nm}"] = int(ok.sum())
    for nm in ("cusum", "mosum", "ccdc"):  # exploratory: class defaults with trend=True
        r, sg, ok = run_nrt(nm, SER["ndvi"], dates, hist, mon)
        hit = r >= 1; k = nm + "_trendTrue"
        out[k] = hit.any(1) & ok; when[k] = np.where(out[k], hit.argmax(1), -1)
    E = EV[S]
    sres = {"n_valid": int(valid.sum()), "n_V_valid": int((V & valid).sum()),
            "bound_alpha0.1": [round((0.1 - pi_hat) / (1 - pi_hat), 4), round(0.1 / (1 - pi_hat), 4)],
            "bound_alpha0.05": [round((0.05 - pi_hat) / (1 - pi_hat), 4), round(0.05 / (1 - pi_hat), 4)], "methods": {}}
    for k, a in out.items():
        a = np.asarray(a, bool)
        doy = [int((dates[mon[when[k][i]]] - dt.date(SEASON[S][1], 1, 1)).days) for i in np.where(a & E)[0]]
        sres["methods"][k] = {"FA_w": wfa(a), "hits": int((a & E).sum()), "events": int(E.sum()),
                              "hits_E24b": int((a & E24b).sum()) if S == "S24" else None,
                              "median_detect_doy": (int(np.median(doy)) if doy else None), "n_alarms_all": int(a.sum())}
        plots[f"{S}|{k}"] = a
    sres["oracle_ratio_max"] = {nm: v.tolist() for nm, v in ratios.items()}
    res["seasons"][S] = sres

# pooled recall
meths = set(res["seasons"]["S24"]["methods"]) & set(res["seasons"]["S25"]["methods"])
res["pooled_recall"] = {}
for k in sorted(meths):
    h = res["seasons"]["S24"]["methods"][k]["hits"] + res["seasons"]["S25"]["methods"][k]["hits"]
    n = res["seasons"]["S24"]["methods"][k]["events"] + res["seasons"]["S25"]["methods"][k]["events"]
    res["pooled_recall"][k] = {"hits": h, "n": n, "recall": round(h / n, 4), "ci": wilson(h, n)}

# criteria
P1 = any(res["seasons"][S]["methods"][m]["FA_w"]["lo"] > 0.10 for S in ("S24", "S25") for m in ("cusum", "mosum"))
P2 = all(res["seasons"][S]["methods"][f"{m}@0.1"]["FA_w"]["lo"] <= res["seasons"][S]["bound_alpha0.1"][1]
         for S in ("S24", "S25") for m in ("K0", "K4"))
k4r = res["pooled_recall"]["K4@0.1"]["recall"]
cal = [m for m in ("cusum", "mosum", "ewma", "ccdc", "iqr")
       if all(res["seasons"][S]["methods"][m]["FA_w"]["est"] <= 0.10 for S in ("S24", "S25"))]
if cal:
    best = max(res["pooled_recall"][m]["recall"] for m in cal); ref = {"type": "calibrated", "methods": cal, "best": best}
else:
    # oracle: threshold on max ratio so that weighted FA on V equals K4's per season
    hits = {}; n_ev = 0
    for nm in ("cusum", "mosum", "ewma", "ccdc", "iqr"):
        hsum = 0
        for S in ("S24", "S25"):
            sc = np.array(res["seasons"][S]["oracle_ratio_max"][nm]); target = res["seasons"][S]["methods"]["K4@0.1"]["FA_w"]["est"]
            best_t = np.inf
            for t in np.unique(sc)[::-1]:
                a = sc >= t
                if (W[V] * a[V]).sum() / W[V].sum() <= target:
                    best_t = t
                else:
                    break
            hsum += int(((sc >= best_t) & EV[S]).sum())
        hits[nm] = hsum
    n_ev = sum(int(EV[S].sum()) for S in ("S24", "S25"))
    best = max(hits.values()) / n_ev; ref = {"type": "oracle", "hits": hits, "best": round(best, 4)}
P3 = (k4r >= 0.5) and (k4r >= best - 0.15)
res["criteria"] = {"P1": bool(P1), "P2": bool(P2), "P3": bool(P3), "P3_reference": ref, "K4_recall": k4r}
for S in ("S24", "S25"):
    del res["seasons"][S]["oracle_ratio_max"]
json.dump(res, open(os.path.join(ROOT, "results", "pilot.json"), "w"), indent=1)
np.savez_compressed(os.path.join(ROOT, "results", "pilot_plots.npz"), **{k.replace("|", "__"): v for k, v in plots.items()})
print(json.dumps(res["criteria"], indent=1))
