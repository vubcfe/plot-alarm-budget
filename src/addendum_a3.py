"""Addendum A3 (exploratory, post hoc; plan in PREREG_ADDENDUM_A3.md). Writes results/addendum_a3.json."""
import datetime as dt, json, os, sys, time
import numpy as np
import pyarrow.parquet as pq

sys.path.insert(0, os.path.dirname(__file__))
from main import (load_coffee, load_pt, pt_groups, nrt_grouped, oracle_threshold, ClusterBoot, inject, BASE, REPS,  # noqa: E402
                  ROOT)
from monitors import drop_cusum, robust_z, capped, k0, common_shock  # noqa: E402

R = os.path.join(ROOT, "results"); t_start = time.time()
SIGNED = ("cusum", "mosum", "ewma")
res = {}


def log(*a):
    print(f"[{time.time() - t_start:.0f}s]", *a, flush=True)


def drop_scores(y, groups, hist, mon):
    """Season score of the drop-only variant (max ratio on dates with a negative process) and fitted flags."""
    out, fitted = {}, {}
    for nm in BASE:
        r, sg, ok = nrt_grouped(nm, y, groups, hist, mon, trend=False)
        fitted[nm] = ok
        if nm in SIGNED:
            out[nm] = np.where(ok, np.where(sg < 0, r, 0.0).max(1), 0.0)
    return out, fitted


def first_cross(series_row, c, t0):
    pre = series_row[:t0].max() if t0 > 0 else -np.inf
    post = series_row[t0:].max()
    return bool(post >= c and pre < c)


# ---------------------------------------------------------------- 1. per-site coffee bound (corrected estimator)
C = load_coffee(); site = C["site"]; review = C["review"]; sample = C["sample"]
dec = ~np.isin(review, ["", "unclear", "not_reviewed"])
u = 1 - 0.025 ** (1 / 100)
sb = {}
for s in np.unique(site):
    m = site == s; n = int(m.sum()); B = int(np.floor(0.1 * n))
    nc = int((m & dec & (review != "stable_coffee")).sum()); unrev = int((m & (sample == "")).sum())
    sb[str(s)] = dict(n=n, B=B, nc_decided=nc, unreviewed=unrev, bound=B / (n - nc), bound_upper=B / (n - nc - u * unrev))
v = [x["bound"] for x in sb.values()]; vu = [x["bound_upper"] for x in sb.values()]
res["coffee_site_bounds"] = dict(min=min(v), max=max(v), max_upper=max(vu), argmax=max(sb, key=lambda k: sb[k]["bound"]), sites=sb)
log("coffee site bounds", res["coffee_site_bounds"]["min"], res["coffee_site_bounds"]["max"], res["coffee_site_bounds"]["max_upper"])

# ---------------------------------------------------------------- 7. timing of coffee losses (descriptive)
dates = C["dates"]; yr = np.array([d.year for d in dates]); mo = np.array([d.month for d in dates])
anom = C["y"] - common_shock(C["y"], site)
timing = {}
for S, (h0, m0) in {"S24": (2023, 2024), "S25": (2024, 2025)}.items():
    E = C["seasons"][S]["E"]
    late = (yr == h0) & (mo >= 10); early = (yr == m0) & (mo <= 2)
    with np.errstate(all="ignore"):
        import warnings
        warnings.simplefilter("ignore")
        a_late = np.nanmedian(anom[:, late], 1); a_early = np.nanmedian(anom[:, early], 1)
    timing[S] = dict(n_events=int(E.sum()),
                     events_median_late_history=float(np.nanmedian(a_late[E])), events_median_early_season=float(np.nanmedian(a_early[E])),
                     events_below_m015_late_history=int((a_late[E] < -0.15).sum()), events_below_m015_early_season=int((a_early[E] < -0.15).sum()),
                     stable_median_early_season=float(np.nanmedian(a_early[C["V"]])))
res["coffee_loss_timing"] = timing
log("timing", timing)

# ---------------------------------------------------------------- 2-5. real data: drop-only oracle, same-score oracle, precision, fitted
pp = np.load(os.path.join(R, "pilot_plots.npz"))
res["coffee_real"] = {}; res["fitted"] = {}
W = C["W"]; groupsC = [(np.arange(len(C["y"])), dates)]
coffee_drop = {}
for S, ss in C["seasons"].items():
    hist, mon, E = ss["hist"], ss["mon"], ss["E"]
    ds, fit = drop_scores(C["y"], groupsC, hist, mon); coffee_drop[S] = ds
    M, valid = drop_cusum(C["y"], site, hist, mon); Z = robust_z(M, site, valid)
    V = C["V"] & valid
    a4 = pp[f"{S}__K4@0.1"].astype(bool); a0 = pp[f"{S}__K0@0.1"].astype(bool)
    tgt = float((W[V] * a4[V]).sum() / W[V].sum())
    out = {"K4@0.1": dict(alarms=int(a4.sum()), on_events=int((a4 & E).sum())), "K0@0.1": dict(alarms=int(a0.sum()), on_events=int((a0 & E).sum()))}
    for nm, sc in list({f"{k}_drop_oracle": v for k, v in ds.items()}.items()) + [("Z_oracle", np.where(valid, Z.max(1), -np.inf)), ("M_oracle", np.where(valid, M.max(1), -np.inf))]:
        c = oracle_threshold(sc, V, W, tgt); a = sc >= c
        out[nm] = dict(FA_w=float((W[V] * a[V]).sum() / W[V].sum()), hits=int((a & E).sum()), events=int(E.sum()), alarms=int(a.sum()))
    res["coffee_real"][S] = dict(target_FA=tgt, **out)
    res["fitted"][f"coffee_{S}"] = {nm: int((fit[nm] & valid).sum()) for nm in BASE} | {"n_valid": int(valid.sum())}
log("coffee real", json.dumps(res["coffee_real"])[:400])

P = load_pt(); y, cell, hist, mon = P["y"], P["cell"], P["hist"], P["mon"]
groupsP = pt_groups(P)
sc_main = np.load(os.path.join(R, "main_pt_scores.npz")); valid = sc_main["valid"]
V = P["kept"] & valid; E = P["changed"] & valid; cb = ClusterBoot(cell); w1 = np.ones(len(y))
pt_drop, fitP = drop_scores(y, groupsP, hist, mon)
res["fitted"]["olive"] = {nm: int((fitP[nm] & valid).sum()) for nm in BASE} | {"n_valid": int(valid.sum())}
M, valid2 = drop_cusum(y, cell, hist, mon); Z = robust_z(M, cell, valid)
Pm = json.load(open(os.path.join(R, "main_pt.json")))
tgt = Pm["methods"]["K4@0.1"]["FA"]["est"]
olive = {}
for nm, sc in list({f"{k}_drop_oracle": v for k, v in pt_drop.items()}.items()) + [("Z_oracle", np.where(valid, Z.max(1), -np.inf)), ("M_oracle", np.where(valid, M.max(1), -np.inf))]:
    c = oracle_threshold(sc, V, w1, tgt); a = sc >= c
    olive[nm] = dict(FA=cb.rate(a, V), recall=cb.rate(a, E), alarms=int((a & valid).sum()), on_changes=int((a & E).sum()))
for k in ("K0@0.1", "K4@0.1", "K4b@0.1", "K0@0.05", "K4@0.05") + tuple(f"oracle_{nm}" for nm in BASE):
    a = sc_main[f"alarm_{k}"].astype(bool)
    olive[k] = dict(alarms=int((a & valid).sum()), on_changes=int((a & E).sum()), precision=float((a & E).sum() / max((a & valid).sum(), 1)))
res["olive_real"] = olive
log("olive real", json.dumps({k: (v.get("recall", {}).get("est"), v.get("alarms"), v.get("on_changes")) for k, v in olive.items()}))

# ---------------------------------------------------------------- 2-3. injected drops: drop-only oracle and same-score oracle
inj_res = {}
for which in ("coffee", "pt"):
    if which == "coffee":
        yy, ss_, Wt = C["y"], site, W
        seasons = [(S, s_["hist"], s_["mon"]) for S, s_ in C["seasons"].items()]
        days = np.array([(d - dates[0]).days for d in dates]); groups = groupsC
    else:
        yy, ss_, Wt = y, cell, w1
        seasons = [("PT", hist, mon)]; groups = groupsP
        days = np.array([(d - P["mid"][0]).days for d in P["mid"]])
    for shape in ("step", "ramp"):
        acc = {k: [] for k in ["K4", "Z_oracle", "M_oracle"] + [f"{nm}_drop_oracle" for nm in SIGNED]}
        fa = []
        for S, h_, m_ in seasons:
            if which == "coffee":
                scS = np.load(os.path.join(R, f"main_coffee_{S}_scores.npz")); valid0 = scS["valid"]
                carriers = C["carriers"] & valid0; ref_mask = C["V"]; dsS = coffee_drop[S]
            else:
                valid0 = valid; carriers = P["kept"] & valid0; ref_mask = P["kept"]; dsS = pt_drop
            for r in range(REPS):
                rng = np.random.default_rng(r)
                yi, inj, t0 = inject(yy, carriers, ss_, m_, rng, 0.15, shape, days[m_])
                Mi, vi = drop_cusum(yi, ss_, h_, m_); Zi = robust_z(Mi, ss_, vi)
                a4, w4 = capped(Zi, ss_, vi, 0.10, 6.0, schedule="linear")
                ref = ref_mask & vi & ~inj
                fa4 = float((Wt[ref] * a4[ref]).sum() / Wt[ref].sum()); fa.append(fa4)
                ii = np.where(inj)[0]
                acc["K4"] += (a4[ii] & (w4[ii] >= t0[ii])).tolist()
                for nm, X in (("Z_oracle", Zi), ("M_oracle", Mi)):
                    c = oracle_threshold(np.where(vi, X.max(1), -np.inf), ref, Wt, fa4)
                    acc[nm] += [first_cross(X[i], c, t0[i]) and vi[i] for i in ii]
                for nm in SIGNED:
                    rr, sg, ok = nrt_grouped(nm, yi, groups, h_, m_, rows=inj, trend=False)
                    c = oracle_threshold(dsS[nm], ref, Wt, fa4)
                    rd = np.where(sg < 0, rr, 0.0)
                    acc[f"{nm}_drop_oracle"] += [first_cross(rd[i], c, t0[i]) and ok[i] for i in ii]
            log(which, shape, S)
        inj_res[f"{which}_{shape}_0.15"] = dict(power={k: float(np.mean(v)) for k, v in acc.items()}, n=len(acc["K4"]), FA_K4_mean=float(np.mean(fa)))
        log(which, shape, inj_res[f"{which}_{shape}_0.15"])
res["injection"] = inj_res

# ---------------------------------------------------------------- 6. site size 2.56 km (olives)
t = pq.read_table(os.path.join(ROOT, "data_pt", "parcels.parquet")).to_pandas()
assert (t["pid"].values == np.arange(len(t))).all()
key = np.stack([np.floor(t["x"].values / 2560).astype(int), np.floor(t["y"].values / 2560).astype(int)], 1)
_, sub = np.unique(key, axis=0, return_inverse=True); sub = sub.ravel()
assert all(len(np.unique(cell[sub == s])) == 1 for s in np.unique(sub))  # sub-cells nest in cells
Ms, vs = drop_cusum(y, sub, hist, mon); Zs = robust_z(Ms, sub, vs)
a4s, _ = capped(Zs, sub, vs, 0.10, 6.0, schedule="linear")
ns = np.bincount(sub[vs])
Vs = P["kept"] & vs; Ea = P["changed"]
size = dict(n_subcells=int(len(np.unique(sub))), n_subcells_with_budget=int((np.floor(0.1 * ns) >= 1).sum()),
            n_monitored=int(vs.sum()), n_valid_512=int(valid.sum()),
            FA=cb.rate(a4s, Vs), recall_all_changed=dict(k=int((a4s & Ea).sum()), n=int(Ea.sum())),
            recall_all_changed_512=dict(k=int((sc_main["alarm_K4@0.1"].astype(bool) & Ea).sum()), n=int(Ea.sum())))
pw = []
carriers = P["kept"] & vs
days = np.array([(d - P["mid"][0]).days for d in P["mid"]])
for r in range(REPS):
    rng = np.random.default_rng(r)
    yi, inj, t0 = inject(y, carriers, sub, mon, rng, 0.15, "step", days[mon])
    Mi, vi = drop_cusum(yi, sub, hist, mon); Zi = robust_z(Mi, sub, vi)
    a4, w4 = capped(Zi, sub, vi, 0.10, 6.0, schedule="linear")
    ii = np.where(inj)[0]; pw += (a4[ii] & (w4[ii] >= t0[ii])).tolist()
size["power_step_0.15"] = float(np.mean(pw)); size["n_injected"] = len(pw)
res["site_size_2560"] = size
log("site size", size)
json.dump(res, open(os.path.join(R, "addendum_a3.json"), "w"), indent=1, default=float)
log("done")
