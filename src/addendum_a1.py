"""Addendum A1 (exploratory, post hoc; plan in PREREG_ADDENDUM_A1.md): per-site bounds, equal treatment within sites,
ties among K4 candidates, K2 arithmetic. Writes results/addendum_a1.json."""
import json, os, sys
import numpy as np
import pyarrow.parquet as pq
from shapely import wkb, STRtree

sys.path.insert(0, os.path.dirname(__file__))
from main import load_coffee, load_pt, ROOT  # noqa: E402
from monitors import drop_cusum, robust_z, common_shock  # noqa: E402

ALPHA = 0.10
R = os.path.join(ROOT, "results")


def site_bounds(site, valid, nc):
    """B_s / (n_s - n_c,s) per site; nc: dict site -> (estimated) number of changed plots among the monitored ones."""
    out = {}
    for s in np.unique(site[valid]):
        n = int(((site == s) & valid).sum()); B = int(np.floor(ALPHA * n))
        out[str(s)] = dict(n=n, B=B, nc=float(nc[s]), bound=B / (n - nc[s]))
    return out


def summ(b):
    v = np.array([x["bound"] for x in b.values()])
    return dict(min=float(v.min()), median=float(np.median(v)), max=float(v.max()), n_sites=len(v),
                n_above_pooled=None)


def mh_or(alarm, g1, g0, strata):
    """Mantel-Haenszel odds ratio of alarm (group g1 vs g0) stratified by strata, RGB 95% CI."""
    num = den = 0.0; sPR = sPSQR = sQS = 0.0; n1 = a1 = n0 = a0 = 0
    for s in np.unique(strata):
        m = strata == s
        a = int((alarm & g1 & m).sum()); b = int((~alarm & g1 & m).sum())
        c = int((alarm & g0 & m).sum()); d = int((~alarm & g0 & m).sum()); n = a + b + c + d
        n1 += a + b; a1 += a; n0 += c + d; a0 += c
        if n == 0 or (a + b) == 0 or (c + d) == 0:
            continue
        Rk, Sk = a * d / n, b * c / n; P, Q = (a + d) / n, (b + c) / n
        num += Rk; den += Sk; sPR += P * Rk; sPSQR += P * Sk + Q * Rk; sQS += Q * Sk
    if num == 0 or den == 0:
        return dict(OR=None, lo=None, hi=None, rate1=a1 / max(n1, 1), rate0=a0 / max(n0, 1), n1=n1, n0=n0)
    var = sPR / (2 * num ** 2) + sPSQR / (2 * num * den) + sQS / (2 * den ** 2)
    orr = num / den; se = np.sqrt(var)
    lo, hi = orr * np.exp(-1.96 * se), orr * np.exp(1.96 * se)
    reading = "similar treatment" if (lo >= 0.67 and hi <= 1.5) else ("differs" if (lo > 1 or hi < 1) else "inconclusive")
    return dict(OR=round(orr, 3), lo=round(lo, 3), hi=round(hi, 3), reading=reading, rate1=round(a1 / n1, 4),
                rate0=round(a0 / n0, 4), n1=n1, n0=n0)


def ties(Z, site, valid, h=6.0):
    n_tied = 0; n_groups = 0
    for s in np.unique(site):
        m = (site == s) & valid
        for k in range(Z.shape[1]):
            v = Z[m, k]; v = v[v >= h]
            if len(v) > 1:
                u, c = np.unique(v, return_counts=True)
                n_tied += int(c[c > 1].sum()); n_groups += int((c > 1).sum())
    return dict(tied_candidates=n_tied, tie_groups=n_groups)


def k2_dead(site, valid, J):
    ns = np.array([((site == s) & valid).sum() for s in np.unique(site[valid])])
    return dict(n_sites=len(ns), sites_cannot_alarm=int((np.floor(ALPHA * ns / J) == 0).sum()))


res = {}
# ---------------------------------------------------------------- olives
P = load_pt(); y, cell, hist, mon = P["y"], P["cell"], P["hist"], P["mon"]
sc = np.load(os.path.join(R, "main_pt_scores.npz")); valid = sc["valid"]
M, valid2 = drop_cusum(y, cell, hist, mon); assert (valid2 == valid).all()
Z = robust_z(M, cell, valid)
E = P["changed"] & valid; V = P["kept"] & valid
nc = {s: int((E & (cell == s)).sum()) for s in np.unique(cell)}
b = site_bounds(cell, valid, nc); pooled = float(np.floor(ALPHA * np.bincount(cell[valid])).sum() / V.sum())
res["olive_site_bounds"] = dict(summ(b), pooled_bound=0.1 / (1 - E.sum() / valid.sum()), pooled_max_share=pooled)
res["olive_site_bounds"]["n_above_pooled"] = int(sum(x["bound"] > res["olive_site_bounds"]["pooled_bound"] for x in b.values()))
# realised FA per cell vs its own bound (deterministic check, reported for completeness)
a4 = sc["alarm_K4@0.1"]
fa_cell = {str(s): float((a4 & V & (cell == s)).sum() / max((V & (cell == s)).sum(), 1)) for s in np.unique(cell[valid])}
res["olive_cell_FA_K4"] = dict(min=min(fa_cell.values()), median=float(np.median(list(fa_cell.values()))), max=max(fa_cell.values()))
# contrasts within cells (kept parcels only)
area = P["area"]; cuts = np.quantile(area[valid], [1 / 3, 2 / 3])
yt = y - common_shock(y, cell); nh = np.isfinite(yt[:, hist]).sum(1)
hcuts = np.quantile(nh[valid], [1 / 3, 2 / 3])
t = pq.read_table(os.path.join(ROOT, "data_pt", "parcels.parquet")).to_pandas()
assert (t["pid"].values == np.arange(len(t))).all()
geoms = [wkb.loads(g) for g in t["wkb"].values]
chg_idx = np.where(E)[0]; tree = STRtree([geoms[i] for i in chg_idx])
near = np.zeros(len(t), bool)
for i in np.where(V)[0]:
    hits = tree.query(geoms[i], predicate="dwithin", distance=10.0)
    near[i] = len(hits) > 0
groups = {"area_small_vs_large": (V & (area <= cuts[0]), V & (area > cuts[1])),
          "history_few_vs_many": (V & (nh <= hcuts[0]), V & (nh > hcuts[1])),
          "near_change_vs_other": (V & near, V & ~near)}
res["olive_equal_treatment"] = {}
for meth in ("K4@0.1", "cusum_norm"):
    al = sc[f"alarm_{meth}"].astype(bool)
    res["olive_equal_treatment"][meth] = {k: mh_or(al, g1, g0, cell) for k, (g1, g0) in groups.items()}
res["olive_equal_treatment"]["cuts"] = dict(area_m2=[float(x) for x in cuts], history_slots=[float(x) for x in hcuts],
                                            n_near=int((V & near).sum()))
res["olive_ties"] = ties(Z, cell, valid)
res["olive_K2"] = k2_dead(cell, valid, 24)

# ---------------------------------------------------------------- coffee
Cf = load_coffee(); site = Cf["site"]; review = Cf["review"]; sample = Cf["sample"]; W = Cf["W"]
dec = ~np.isin(review, ["", "unclear", "not_reviewed"])
nc_c, pis = {}, {}
for s in np.unique(site):
    m = dec & (site == s)
    pis[s] = float((W[m] * (review[m] != "stable_coffee")).sum() / W[m].sum()) if W[m].sum() > 0 else 0.0
for S in ("S24", "S25"):
    se = Cf["seasons"][S]
    M_c, val_c = drop_cusum(Cf["y"], site, se["hist"], se["mon"])
    ncs = {s: pis[s] * ((site == s) & val_c).sum() for s in np.unique(site)}
    bc = site_bounds(site, val_c, ncs)
    res[f"coffee_{S}_site_bounds"] = dict(summ(bc), pi_site={str(k): round(v, 4) for k, v in pis.items()},
                                          sites={k: round(v["bound"], 4) for k, v in bc.items()})
    res[f"coffee_{S}_ties"] = ties(robust_z(M_c, site, val_c), site, val_c)
    res[f"coffee_{S}_K2"] = k2_dead(site, val_c, 12)
# Clopper-Pearson upper limit for the never-flagged stratum (0 changes among 100), and the pooled bound it implies
u = 1 - 0.025 ** (1 / 100)
ctrl = sample == "control"; scr = dec & ~ctrl
non_scr = float((review[scr] != "stable_coffee").sum()); n_scr = float(scr.sum())
pi_u = (non_scr + 898 * u) / (n_scr + 898)
res["coffee_pi_upper"] = dict(stratum_upper=round(u, 4), pi_hat=round(Cf["pi"], 4), pi_upper=round(pi_u, 4),
                              bound_hat=round(0.1 / (1 - Cf["pi"]), 4), bound_upper=round(0.1 / (1 - pi_u), 4))
# coffee area terciles (counts only)
json.dump(res, open(os.path.join(R, "addendum_a1.json"), "w"), indent=1, default=float)
print(json.dumps(res, indent=1, default=float)[:6000])
