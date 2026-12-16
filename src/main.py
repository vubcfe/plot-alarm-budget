"""Main study (PREREGISTRATION.md, frozen 2026-12-15 23:38:20 +07).

Usage: main.py coffee | pt | inject_coffee | inject_pt
"""
import datetime as dt, hashlib, json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from monitors import drop_cusum, k0, k2, capped, robust_z, run_nrt, common_shock, conformal_p

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = ("cusum", "mosum", "ewma", "ccdc", "iqr")
B = 5000
DELTAS = (0.05, 0.10, 0.15, 0.20, 0.30)
REPS = 20


def sha(f):
    return hashlib.sha256(open(os.path.join(ROOT, f), "rb").read()).hexdigest()


def wilson(k, n):
    if n == 0:
        return [None, None]
    p = k / n; zq = 1.96; d = 1 + zq**2 / n; c = p + zq**2 / (2 * n); r = zq * np.sqrt(p * (1 - p) / n + zq**2 / (4 * n**2))
    return [round((c - r) / d, 4), round((c + r) / d, 4)]


def bh(p, q):
    """Benjamini-Hochberg on finite p (NaN never listed)."""
    ok = np.isfinite(p); m = ok.sum(); ps = np.sort(p[ok])
    k = np.where(ps <= q * np.arange(1, m + 1) / m)[0]
    thr = ps[k[-1]] if len(k) else -1.0
    return ok & (p <= thr)


# ------------------------------------------------------------------ data
def load_coffee():
    z = np.load(os.path.join(ROOT, "results", "series.npz"))
    dates = [dt.date.fromisoformat(s) for s in z["dates"]]
    obs = z["clear"] >= 0.5
    y = np.where(obs, z["ndvi"], np.nan)
    yr = np.array([d.year for d in dates])
    review, sample = z["review"], z["sample"]
    W = np.where(sample == "control", 898 / 100, 1.0)
    V = review == "stable_coffee"
    dec = ~np.isin(review, ["", "unclear", "not_reviewed"])
    pi = float((W[dec] * (review[dec] != "stable_coffee")).sum() / W[dec].sum())
    seasons = {}
    for S, (h0, m0) in {"S24": (2023, 2024), "S25": (2024, 2025)}.items():
        seasons[S] = dict(hist=np.where(yr == h0)[0], mon=np.where(yr == m0)[0],
                          E=np.isin(review, ["lost_from_2024", "temporary_2024"]) if S == "S24" else review == "lost_from_2025")
    return dict(y=y, dates=dates, site=z["site"], review=review, sample=sample, W=W, V=V, pi=pi, seasons=seasons,
                area=z["area_ha"], carriers=(V | (sample == "")))


def slot_mid(k):
    yr, h = 2021 + k // 24, k % 24
    return dt.date(yr, h // 2 + 1, 8 if h % 2 == 0 else 23)


def load_pt():
    z = np.load(os.path.join(ROOT, "results", "pt_series.npz"))
    sd = z["slot_date"]; cell = z["cell"]
    cdates = [[dt.date.fromisoformat(s) if s else slot_mid(k) for k, s in enumerate(row)] for row in sd]
    return dict(y=z["ndvi"].astype("f8"), cell=cell, kept=z["kept"].astype(bool), changed=z["changed"].astype(bool),
                area=z["area"], y2023=z["y2023"], cdates=cdates, hist=np.arange(24), mon=np.arange(24, 72),
                mid=[slot_mid(k) for k in range(72)])


# ------------------------------------------------------------------ monitors
def kfam(y, site, hist, mon, cps, alphas=(0.05, 0.10)):
    M, valid = drop_cusum(y, site, hist, mon)
    Z = robust_z(M, site, valid)
    out, when = {}, {}
    for a in alphas:
        out[f"K0@{a}"], _ = k0(M, site, valid, a); when[f"K0@{a}"] = np.where(out[f"K0@{a}"], len(mon) - 1, -1)
        out[f"K4@{a}"], when[f"K4@{a}"] = capped(Z, site, valid, a, 6.0, schedule="linear")
        out[f"K4b@{a}"], when[f"K4b@{a}"] = capped(M, site, valid, a, 5.0, schedule="linear")
        out[f"K2@{a}"], when[f"K2@{a}"] = k2(M, site, valid, a, cps)
    p0 = conformal_p(M[:, -1], site, valid)
    return M, valid, out, when, p0


def nrt_grouped(name, y, groups, hist, mon, rows=None, **cfg):
    """groups: list of (row_index_array, dates list). Returns ratio, sign (N, len(mon)) and ok (N,), zero elsewhere."""
    N = len(y); ratio = np.zeros((N, len(mon))); sign = np.zeros((N, len(mon))); ok = np.zeros(N, bool)
    for idx, dates in groups:
        if rows is not None:
            idx = idx[rows[idx]]
        if len(idx) == 0:
            continue
        r, s, o = run_nrt(name, y[idx], dates, hist, mon, **cfg)
        ratio[idx], sign[idx], ok[idx] = r, s, o
    return ratio, sign, ok


def baselines(y, groups, hist, mon, site, rows=None, extra=True):
    """Alarm, first-alarm index and max ratio for the five baselines; drop-only, normalised and trend=True if extra."""
    out, when, score = {}, {}, {}
    for nm in BASE:
        r, sg, ok = nrt_grouped(nm, y, groups, hist, mon, rows, trend=False)
        hit = r >= 1
        out[nm] = hit.any(1) & ok; first = np.where(out[nm], hit.argmax(1), -1); when[nm] = first
        score[nm] = np.where(ok, r.max(1), 0.0)
        if extra:
            neg = np.zeros(len(y), bool); i = np.where(first >= 0)[0]; neg[i] = sg[i, first[i]] < 0
            out[nm + "_drop"] = out[nm] & neg; when[nm + "_drop"] = np.where(out[nm + "_drop"], first, -1)
    if extra:
        yn = y - common_shock(y, site)
        for nm in ("cusum", "mosum"):
            r, sg, ok = nrt_grouped(nm, yn, groups, hist, mon, rows, trend=False)
            hit = r >= 1; k = nm + "_norm"
            out[k] = hit.any(1) & ok; when[k] = np.where(out[k], hit.argmax(1), -1); score[k] = np.where(ok, r.max(1), 0.0)
            r, sg, ok = nrt_grouped(nm if nm != "ccdc" else nm, y, groups, hist, mon, rows)
            k = nm + "_trendTrue"; hit = r >= 1
            out[k] = hit.any(1) & ok; when[k] = np.where(out[k], hit.argmax(1), -1)
        r, sg, ok = nrt_grouped("ccdc", y, groups, hist, mon, rows)
        hit = r >= 1; out["ccdc_trendTrue"] = hit.any(1) & ok; when["ccdc_trendTrue"] = np.where(out["ccdc_trendTrue"], hit.argmax(1), -1)
    return out, when, score


def oracle_threshold(score, ref, w, target):
    """Smallest threshold c over observed scores (or inf) with weighted rate of score >= c on ref <= target."""
    s, ww = score[ref], w[ref]; tot = ww.sum()
    best = np.inf
    for c in np.unique(s)[::-1]:
        if ww[s >= c].sum() / tot <= target + 1e-12:
            best = c
        else:
            break
    return best


def oracle_threshold_upper(score, ref, w, c):
    """The largest observed score strictly below c (FA just above the matched FA); c itself if none."""
    s = np.unique(score[ref]); below = s[s < c]
    return below.max() if len(below) else c


# ------------------------------------------------------------------ bootstrap helpers
class CoffeeBoot:
    def __init__(self, C):
        rng = np.random.default_rng(0); V = C["V"]; s = C["sample"]
        self.iS = np.where(V & (s == "screened"))[0]; self.iC = np.where(V & (s == "control"))[0]; self.W = C["W"]
        self.idx = [np.concatenate([rng.choice(self.iS, len(self.iS)), rng.choice(self.iC, len(self.iC))]) for _ in range(B)]

    def fa(self, a, lo=2.5, hi=97.5):
        W = self.W; V = np.concatenate([self.iS, self.iC])
        est = (W[V] * a[V]).sum() / W[V].sum()
        bs = np.array([(W[i] * a[i]).sum() / W[i].sum() for i in self.idx])
        return dict(est=round(float(est), 4), lo=round(float(np.percentile(bs, lo)), 4), hi=round(float(np.percentile(bs, hi)), 4),
                    screened=f"{int(a[self.iS].sum())}/{len(self.iS)}", control=f"{int(a[self.iC].sum())}/{len(self.iC)}")


class ClusterBoot:
    def __init__(self, cluster, seed=0):
        self.cl = cluster; self.nc = int(cluster.max()) + 1
        rng = np.random.default_rng(seed)
        self.draw = rng.integers(0, self.nc, size=(B, self.nc))
        self.mult = np.stack([np.bincount(d, minlength=self.nc) for d in self.draw])  # (B, nc)

    def rate(self, a, mask, lo=2.5, hi=97.5):
        num = np.bincount(self.cl[mask], weights=a[mask].astype(float), minlength=self.nc)
        den = np.bincount(self.cl[mask], minlength=self.nc).astype(float)
        bs = (self.mult @ num) / np.maximum(self.mult @ den, 1)
        return dict(est=round(float(num.sum() / den.sum()), 4), lo=round(float(np.percentile(bs, lo)), 4),
                    hi=round(float(np.percentile(bs, hi)), 4), k=int(num.sum()), n=int(den.sum()))

    def diff(self, a1, a2, mask, lo=2.5, hi=97.5):
        n1 = np.bincount(self.cl[mask], weights=a1[mask].astype(float), minlength=self.nc)
        n2 = np.bincount(self.cl[mask], weights=a2[mask].astype(float), minlength=self.nc)
        den = np.bincount(self.cl[mask], minlength=self.nc).astype(float)
        bs = (self.mult @ (n1 - n2)) / np.maximum(self.mult @ den, 1)
        return dict(est=round(float((n1.sum() - n2.sum()) / den.sum()), 4), lo=round(float(np.percentile(bs, lo)), 4),
                    hi=round(float(np.percentile(bs, hi)), 4))


def doy_med(when, a, mon, dates, start):
    i = np.where(a)[0]
    if len(i) == 0:
        return None
    return int(np.median([(dates[mon[when[j]]] - start).days for j in i]))


# ------------------------------------------------------------------ coffee
def run_coffee():
    C = load_coffee(); bt = CoffeeBoot(C); y, site = C["y"], C["site"]
    groups = [(np.arange(len(y)), C["dates"])]
    res = {"pi_hat": round(C["pi"], 4), "bound": round(0.1 / (1 - C["pi"]), 4), "seasons": {}}
    mo = np.array([d.month for d in C["dates"]])
    for S, ss in C["seasons"].items():
        hist, mon, E = ss["hist"], ss["mon"], ss["E"]
        cps = [int(np.where(mo[mon] == k)[0][-1]) for k in range(1, 13) if (mo[mon] == k).any()]
        M, valid, out, when, p0 = kfam(y, site, hist, mon, cps)
        bo, bw, bs = baselines(y, groups, hist, mon, site)
        out.update(bo); when.update(bw)
        R = {}
        for k, a in out.items():
            a = np.asarray(a, bool)
            R[k] = {"FA_w": bt.fa(a), "FA_w_97.5": bt.fa(a, 1.25, 98.75), "hits": int((a & E).sum()), "events": int(E.sum()),
                    "median_detect_doy": doy_med(when[k], a & E, mon, C["dates"], C["dates"][mon[0]])}
        for q in (0.10, 0.20):
            L = bh(p0, q)
            R[f"BH@{q}"] = {"listed": int(L.sum()), "listed_V": int((L & C["V"]).sum()), "listed_E": int((L & E).sum()),
                            "listed_reviewed": int((L & (C["review"] != "")).sum()), "FA_w": bt.fa(L)}
        # area terciles (exploratory) for K4@0.1 on V
        a = out["K4@0.1"]; t = np.quantile(C["area"][C["V"]], [1 / 3, 2 / 3])
        terc = np.digitize(C["area"], t)
        R["K4@0.1_terciles"] = {str(k): {"FA_unweighted": f"{int((a & C['V'] & (terc == k)).sum())}/{int((C['V'] & (terc == k)).sum())}"} for k in range(3)}
        res["seasons"][S] = {"n_valid": int(valid.sum()), "methods": R}
        np.savez_compressed(os.path.join(ROOT, "results", f"main_coffee_{S}_scores.npz"),
                            **{f"score_{k}": v for k, v in bs.items()}, M=M, valid=valid, p0=p0)
    H2c = [S for S in res["seasons"] if any(res["seasons"][S]["methods"][f"{m}_norm"]["FA_w_97.5"]["lo"] > 0.10 for m in ("cusum", "mosum"))]
    res["H2_coffee_seasons_pass"] = H2c
    res["code_sha256"] = {f: sha(f"src/{f}") for f in ("monitors.py", "main.py")}
    json.dump(res, open(os.path.join(ROOT, "results", "main_coffee.json"), "w"), indent=1)
    print(json.dumps({"H2_coffee_seasons_pass": H2c}, indent=1))


# ------------------------------------------------------------------ PT
def pt_groups(P, rows=None):
    by = {}
    for c, ds in enumerate(P["cdates"]):
        by.setdefault(tuple(ds), []).append(c)
    out = []
    for ds, cs in by.items():
        idx = np.where(np.isin(P["cell"], cs))[0]
        out.append((idx, list(ds)))
    return out


def run_pt():
    P = load_pt(); y, cell, hist, mon = P["y"], P["cell"], P["hist"], P["mon"]
    t0 = time.time()
    cps = [mon[0] - mon[0] + 2 * m + 1 for m in range(24)]  # second half-month slot of each month, as index into mon
    M, valid, out, when, p0 = kfam(y, cell, hist, mon, cps)
    groups = pt_groups(P)
    bo, bw, bs = baselines(y, groups, hist, mon, cell)
    out.update(bo); when.update(bw)
    V = P["kept"] & valid; E = P["changed"] & valid
    pi = float(E.sum() / valid.sum())
    cb = ClusterBoot(cell)
    R = {}
    for k, a in out.items():
        a = np.asarray(a, bool)
        R[k] = {"FA": cb.rate(a, V), "FA_97.5": cb.rate(a, V, 1.25, 98.75), "recall": cb.rate(a, E),
                "median_detect_date": (str(P["mid"][mon[int(np.median(when[k][a & E]))]]) if (a & E).any() else None),
                "n_alarms": int(a.sum())}
    # oracle baselines matched to K4@0.1 FA
    tgt = R["K4@0.1"]["FA"]["est"]; w1 = np.ones(len(y))
    orc = {}
    for nm in BASE:
        c = oracle_threshold(bs[nm], V, w1, tgt); a = bs[nm] >= c
        orc[nm] = {"threshold": float(c), "FA": cb.rate(a, V), "recall": cb.rate(a, E)}
        out[f"oracle_{nm}"] = a
    for nm in BASE:  # exploratory (D4): next threshold below the matched one
        cu = oracle_threshold_upper(bs[nm], V, w1, orc[nm]["threshold"]); a = bs[nm] >= cu
        orc[nm]["upper"] = {"FA": cb.rate(a, V), "recall": cb.rate(a, E)}
    best = max(BASE, key=lambda nm: orc[nm]["recall"]["est"])
    H3 = cb.diff(out["K4@0.1"], out[f"oracle_{best}"], E)
    # oracle matched at the bound alpha/(1-pi) (exploratory)
    orc_b = {}
    for nm in BASE:
        c = oracle_threshold(bs[nm], V, w1, 0.1 / (1 - pi)); a = bs[nm] >= c
        orc_b[nm] = {"FA": cb.rate(a, V), "recall": cb.rate(a, E)}
    # H5 terciles
    t = np.quantile(P["area"][V], [1 / 3, 2 / 3]); terc = np.digitize(P["area"], t)
    a = out["K4@0.1"]
    H5 = {str(k): cb.rate(a, V & (terc == k), 0.8333, 99.1667) for k in range(3)}
    n0 = V & (terc == 0); n2 = V & (terc == 2)
    num0 = np.bincount(cell[n0], weights=a[n0].astype(float), minlength=cb.nc); den0 = np.bincount(cell[n0], minlength=cb.nc)
    num2 = np.bincount(cell[n2], weights=a[n2].astype(float), minlength=cb.nc); den2 = np.bincount(cell[n2], minlength=cb.nc)
    bsd = (cb.mult @ num0) / np.maximum(cb.mult @ den0, 1) - (cb.mult @ num2) / np.maximum(cb.mult @ den2, 1)
    H5_diff = {"est": round(float(num0.sum() / den0.sum() - num2.sum() / den2.sum()), 4),
               "lo": round(float(np.percentile(bsd, 2.5)), 4), "hi": round(float(np.percentile(bsd, 97.5)), 4)}
    bound = 0.1 / (1 - pi)
    # BH
    BHr = {}
    for q in (0.10, 0.20):
        L = bh(p0, q) & valid
        BHr[str(q)] = {"listed": int(L.sum()), "true_changes": int((L & E).sum()),
                       "FDP": round(float((L & V).sum() / max(L.sum(), 1)), 4)}
    # recall by 2023 crop (exploratory)
    crops = {}
    for c in np.unique(P["y2023"][E]):
        m = E & (P["y2023"] == c)
        if m.sum() >= 8:
            crops[c] = {"n": int(m.sum()), "K4@0.1": int((out["K4@0.1"] & m).sum()),
                        **{f"oracle_{nm}": int((out[f"oracle_{nm}"] & m).sum()) for nm in BASE}}
    crit = {
        "H1": any(R[m]["FA_97.5"]["lo"] > 0.10 for m in ("cusum", "mosum")),
        "H2_pt": any(R[f"{m}_norm"]["FA_97.5"]["lo"] > 0.10 for m in ("cusum", "mosum")),
        "H3": H3["lo"] > -0.10, "H3_best_oracle": best, "H3_diff": H3,
        "H5": all(H5[k]["lo"] <= bound for k in H5),
    }
    res = {"n_valid": int(valid.sum()), "n_V": int(V.sum()), "n_E": int(E.sum()), "pi_hat": round(pi, 5), "bound": round(bound, 4),
           "methods": R, "oracle_at_K4": orc, "oracle_at_bound": orc_b, "H5_terciles": H5, "H5_small_minus_large": H5_diff,
           "tercile_cuts_m2": [float(x) for x in t], "BH": BHr, "recall_by_crop": crops, "criteria": crit,
           "runtime_s": round(time.time() - t0, 1), "code_sha256": {f: sha(f"src/{f}") for f in ("monitors.py", "main.py")}}
    json.dump(res, open(os.path.join(ROOT, "results", "main_pt.json"), "w"), indent=1)
    np.savez_compressed(os.path.join(ROOT, "results", "main_pt_scores.npz"), **{f"score_{k}": v for k, v in bs.items()},
                        **{f"alarm_{k}": np.asarray(v, bool) for k, v in out.items()},
                        **{f"when_{k}": np.asarray(v) for k, v in when.items()}, valid=valid, p0=p0)
    print(json.dumps(crit, indent=1, default=str))


# ------------------------------------------------------------------ injection
def inject(y, carriers, site, mon, rng, delta, shape, mon_days):
    yi = y.copy(); inj = np.zeros(len(y), bool); t0 = np.full(len(y), -1)
    kmax = int(np.ceil(2 / 3 * len(mon)))
    for s in np.unique(site):
        c = np.where(carriers & (site == s))[0]
        if len(c) == 0:
            continue
        m = max(1, int(round(0.05 * len(c))))
        for i in rng.choice(c, m, replace=False):
            k = int(rng.integers(0, kmax)); inj[i] = True; t0[i] = k
            if shape == "step":
                f = np.r_[np.zeros(k), np.ones(len(mon) - k)]
            else:
                d = mon_days - mon_days[k]; f = np.clip(d / 90.0, 0, 1) * (d >= 0)
            yi[i, mon] = yi[i, mon] - delta * f
    return yi, inj, t0


def run_inject(which):
    if which == "coffee":
        C = load_coffee(); y, site = C["y"], C["site"]; W = C["W"]
        seasons = [(S, ss["hist"], ss["mon"]) for S, ss in C["seasons"].items()]
        carriers0 = C["carriers"]; groups = [(np.arange(len(y)), C["dates"])]
        days = np.array([(d - C["dates"][0]).days for d in C["dates"]])
        mo = np.array([d.month for d in C["dates"]])
    else:
        P = load_pt(); y, site = P["y"], P["cell"]; W = np.ones(len(y))
        seasons = [("PT", P["hist"], P["mon"])]; groups = pt_groups(P)
        days = np.array([(d - P["mid"][0]).days for d in P["mid"]])
    rows_out = []
    t_start = time.time()
    for S, hist, mon in seasons:
        if which == "coffee":
            sc = np.load(os.path.join(ROOT, "results", f"main_coffee_{S}_scores.npz"))
            cps = [int(np.where(mo[mon] == k)[0][-1]) for k in range(1, 13) if (mo[mon] == k).any()]
            ref_mask = C["V"]
        else:
            sc = np.load(os.path.join(ROOT, "results", "main_pt_scores.npz")); cps = [2 * m + 1 for m in range(24)]
            ref_mask = P["kept"]
        valid0 = sc["valid"]; carriers = carriers0 & valid0 if which == "coffee" else P["kept"] & valid0
        base_score = {nm: sc[f"score_{nm}"] for nm in BASE}
        configs = [(d, "step", 0.05) for d in DELTAS] + [(d, "ramp", 0.05) for d in DELTAS] + [(0.15, "step", 0.10)]
        for delta, shape, rate in configs:
            for r in range(REPS):
                rng = np.random.default_rng(r)
                if rate == 0.05:
                    yi, inj, t0 = inject(y, carriers, site, mon, rng, delta, shape, days[mon])
                else:
                    yi, inj, t0 = inject_rate(y, carriers, site, mon, rng, delta, rate)
                M, valid = drop_cusum(yi, site, hist, mon)
                Z = robust_z(M, site, valid)
                a4, w4 = capped(Z, site, valid, 0.10, 6.0, schedule="linear")
                a0, _ = k0(M, site, valid, 0.10)
                ref = ref_mask & valid & ~inj
                fa4 = float((W[ref] * a4[ref]).sum() / W[ref].sum())
                det4 = inj & a4 & (w4 >= t0)
                rec = {"season": S, "delta": delta, "shape": shape, "rate": rate, "rep": r, "n_inj": int(inj.sum()),
                       "FA_K4": round(fa4, 5), "FA_K0": round(float((W[ref] * a0[ref]).sum() / W[ref].sum()), 5),
                       "det_K4": det4.astype(int)[inj].tolist(), "det_K0": (inj & a0).astype(int)[inj].tolist(),
                       "site_inj": site[inj].tolist(),
                       "delay_K4": [int(days[mon[w4[i]]] - days[mon[t0[i]]]) for i in np.where(det4)[0]]}
                for nm in BASE:
                    rr, sg, ok = nrt_grouped(nm, yi, groups, hist, mon, rows=inj, trend=False)
                    c = oracle_threshold(base_score[nm], ref, W, fa4)
                    ii = np.where(inj)[0]
                    pre = np.array([rr[i, :t0[i]].max() if t0[i] > 0 else 0.0 for i in ii])
                    post = np.array([rr[i, t0[i]:].max() for i in ii])
                    det = (post >= c) & (pre < c) & ok[ii]
                    rec[f"det_{nm}"] = det.astype(int).tolist()
                    rec[f"delay_{nm}"] = [int(days[mon[t0[i] + int(np.argmax(rr[i, t0[i]:] >= c))]] - days[mon[t0[i]]])
                                          for i, d_ in zip(ii, det) if d_]
                    rec[f"detnom_{nm}"] = ((post >= 1) & (pre < 1) & ok[ii]).astype(int).tolist()
                    rec[f"thr_{nm}"] = float(c)
                    # exploratory (DEVIATIONS D4): next threshold below c, whose FA is just above K4's
                    cu = oracle_threshold_upper(base_score[nm], ref, W, c)
                    rec[f"detup_{nm}"] = ((post >= cu) & (pre < cu) & ok[ii]).astype(int).tolist()
                rows_out.append(rec)
            print(S, delta, shape, rate, f"{time.time() - t_start:.0f}s", flush=True)
    json.dump({"rows": rows_out, "code_sha256": {f: sha(f"src/{f}") for f in ("monitors.py", "main.py")}},
              open(os.path.join(ROOT, "results", f"inject_{which}.json"), "w"))


def inject_rate(y, carriers, site, mon, rng, delta, rate):
    yi = y.copy(); inj = np.zeros(len(y), bool); t0 = np.full(len(y), -1)
    kmax = int(np.ceil(2 / 3 * len(mon)))
    for s in np.unique(site):
        c = np.where(carriers & (site == s))[0]
        if len(c) == 0:
            continue
        for i in rng.choice(c, max(1, int(round(rate * len(c)))), replace=False):
            k = int(rng.integers(0, kmax)); inj[i] = True; t0[i] = k
            yi[i, mon[k:]] -= delta
    return yi, inj, t0


if __name__ == "__main__":
    {"coffee": run_coffee, "pt": run_pt, "inject_coffee": lambda: run_inject("coffee"),
     "inject_pt": lambda: run_inject("pt")}[sys.argv[1]]()
