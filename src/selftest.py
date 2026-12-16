"""Code check on synthetic data with known truth (no real outcome is read).

Case A: i.i.d. Gaussian noise around a plot level, real date grid and a cloud mask drawn i.i.d. per plot-date with
probability 0.55 of being observed. Every plot is stable, so the realised false-alarm rate should be:
- conformal K0/K2 <= alpha (finite-sample, exchangeable plots);
- nrt CuSum / MoSum close to their nominal 0.05 if their assumptions hold (white noise, harmonic model).
Case B: same with AR(1) noise (phi = 0.6) and a site-wide common shock; plots stay exchangeable, so the conformal
rules should still hold, while CuSum / MoSum may drift away from nominal.
"""
import datetime as dt, sys
import numpy as np
sys.path.insert(0, __import__("os").path.dirname(__file__))
from monitors import drop_cusum, k0, k2, run_nrt

z = np.load(__import__("os").path.join(__import__("os").path.dirname(__file__), "..", "results", "series.npz"))
dates = [dt.date.fromisoformat(s) for s in z["dates"]]
yr = np.array([d.year for d in dates]); mo = np.array([d.month for d in dates])
hist = np.where(yr == 2023)[0]; mon = np.where(yr == 2024)[0]
idx = np.concatenate([hist, mon]); D = [dates[i] for i in idx]
h = np.arange(len(hist)); m = np.arange(len(hist), len(idx))
cps = [m.tolist().index(m[(mo[mon] == k)][-1]) for k in range(1, 13) if (mo[mon] == k).any()]
rng = np.random.default_rng(0)
N, S = 2000, 10
site = np.repeat(np.arange(S), N // S)
RES = {}
for case in ("A_iid", "B_ar1_shock"):
    lvl = rng.normal(0.7, 0.05, N)[:, None]
    if case == "A_iid":
        e = rng.normal(0, 0.03, (N, len(idx)))
    else:
        e = np.zeros((N, len(idx))); w = rng.normal(0, 0.03, (N, len(idx)))
        for k in range(len(idx)):
            e[:, k] = (0.6 * e[:, k - 1] if k else 0) + w[:, k]
        e += np.repeat(rng.normal(0, 0.04, (S, len(idx))), N // S, 0)
    y = lvl + e
    y[rng.random(y.shape) > 0.55] = np.nan
    M, valid = drop_cusum(y, site, h, m)
    out = {}
    for a in (0.05, 0.10):
        out[f"K0@{a}"] = k0(M, site, valid, a)[0][valid].mean()
        out[f"K2@{a}"] = k2(M, site, valid, a, cps)[0][valid].mean()
    for nm in ("cusum", "mosum"):
        for tr in (True, False):
            r, sg, ok = run_nrt(nm, y, D, h, m, trend=tr)
            out[f"{nm}_trend{tr}"] = ((r >= 1).any(1) & ok).sum() / ok.sum()
            out[f"{nm}_trend{tr}_fitted"] = ok.mean()
    RES[case] = {k: round(float(v), 3) for k, v in out.items()}
    print(case, RES[case], flush=True)
__import__("json").dump(RES, open(__import__("os").path.join(__import__("os").path.dirname(__file__), "..", "results", "selftest.json"), "w"), indent=1)
