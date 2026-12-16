"""Post hoc descriptive diagnostics (not preregistered): why per-plot boundaries fail on stable plots.

For stable plots, in the monitoring season of each data set:
- share of the NDVI variance of a plot explained by its site median (R^2 of y on c(t), observed dates);
- lag-1 autocorrelation of the shock-removed, history-standardised series e_i(t) on consecutive observed dates;
- mean of e_i(t) in the season (a level shift between history and season of stable plots).
Output results/diagnostics.json.
"""
import datetime as dt, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from monitors import common_shock

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def stats(y, site, hist, mon, V):
    c = common_shock(y, site); yt = y - c
    with np.errstate(all="ignore"):
        mu = np.nanmedian(yt[:, hist], 1); sig = np.maximum(1.4826 * np.nanmedian(np.abs(yt[:, hist] - mu[:, None]), 1), 0.01)
    r2, ac, me, mraw = [], [], [], []
    for i in np.where(V)[0]:
        yy, cc = y[i, mon], c[i, mon] if c.ndim == 2 else c[mon]
        m = np.isfinite(yy) & np.isfinite(cc)
        if m.sum() < 8:
            continue
        r2.append(np.corrcoef(yy[m], cc[m])[0, 1] ** 2)
        e = (mu[i] - yt[i, mon]) / sig[i]; e = e[np.isfinite(e)]
        ac.append(np.corrcoef(e[:-1], e[1:])[0, 1]); me.append(e.mean())
        er = (np.nanmedian(y[i, hist]) - y[i, mon]); mraw.append(np.nanmean(er) / sig[i])
    q = lambda a: [round(float(x), 3) for x in np.nanquantile(a, [0.25, 0.5, 0.75])]
    return {"n": len(r2), "R2_site_median_q": q(r2), "lag1_acf_e_q": q(ac), "mean_e_q": q(me), "mean_raw_drop_std_q": q(mraw)}


out = {}
z = np.load(os.path.join(ROOT, "results", "series.npz"))
dates = [dt.date.fromisoformat(s) for s in z["dates"]]; yr = np.array([d.year for d in dates])
y = np.where(z["clear"] >= 0.5, z["ndvi"], np.nan); V = z["review"] == "stable_coffee"
for S, (h0, m0) in {"coffee_S24": (2023, 2024), "coffee_S25": (2024, 2025)}.items():
    out[S] = stats(y, z["site"], np.where(yr == h0)[0], np.where(yr == m0)[0], V)
p = os.path.join(ROOT, "results", "pt_series.npz")
if os.path.exists(p):
    zp = np.load(p); rng = np.random.default_rng(0)
    Vp = zp["kept"].astype(bool); idx = np.where(Vp)[0]; Vs = np.zeros(len(Vp), bool); Vs[rng.choice(idx, 3000, replace=False)] = True
    out["olive"] = stats(zp["ndvi"].astype(float), zp["cell"], np.arange(24), np.arange(24, 72), Vs)
    out["olive"]["note"] = "random 3000 kept parcels, seed 0"
json.dump(out, open(os.path.join(ROOT, "results", "diagnostics.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
