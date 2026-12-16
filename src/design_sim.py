"""Design simulation used to choose the candidate rule of K4 (h, schedule) before the real series were analysed.

Re-run with the final code (the original scratch versions are kept in ideation/cap_check*.py). Synthetic plots on the real
coffee date grid (history 2023, season 2024), 10 sites of 100 plots, clouds i.i.d. with 45% of dates missing, 5% of
plots receive a step drop of 0.1, 0.2 or 0.3 at a random date of the season. Two noise models: i.i.d. Gaussian, and
heavy-tailed AR(1) (t3, phi = 0.7) plus a site-wide shock. 15 replicates each. Writes results/design_sim.json."""
import datetime as dt, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from monitors import drop_cusum, capped, k0, robust_z  # noqa: E402

ROOT = os.path.join(os.path.dirname(__file__), "..")
z = np.load(os.path.join(ROOT, "results", "series.npz")); dates = [dt.date.fromisoformat(s) for s in z["dates"]]
yr = np.array([d.year for d in dates]); idx = np.where(yr <= 2024)[0]
h = np.where(yr[idx] == 2023)[0]; m = np.where(yr[idx] == 2024)[0]
rng = np.random.default_rng(3); N, S = 1000, 10; site = np.repeat(np.arange(S), N // S)
out = {}
for case in ("iid", "ar1_shock_heavy"):
    res = {}
    for rep in range(15):
        lvl = rng.normal(0.7, 0.05, N)[:, None]
        if case == "iid":
            e = rng.normal(0, 0.03, (N, len(idx)))
        else:
            w = rng.standard_t(3, (N, len(idx))) * 0.02; e = np.zeros_like(w)
            for k in range(len(idx)):
                e[:, k] = (0.7 * e[:, k - 1] if k else 0) + w[:, k]
            e += np.repeat(rng.normal(0, 0.04, (S, len(idx))), N // S, 0)
        y = lvl + e; y[rng.random(y.shape) > 0.55] = np.nan
        chg = rng.random(N) < 0.05; onset = rng.integers(0, len(m), N); dlt = rng.choice([0.1, 0.2, 0.3], N)
        for i in np.where(chg)[0]:
            y[i, m[onset[i]]:] -= dlt[i]
        M, valid = drop_cusum(y, site, h, m); st = ~chg & valid; Z = robust_z(M, site, valid)
        for nm, sc, hh in (("M_h5", M, 5), ("Z_h4", Z, 4), ("Z_h6", Z, 6), ("Z_h8", Z, 8)):
            for sch in ("greedy", "linear"):
                al, _ = capped(sc, site, valid, 0.10, hh, schedule=sch)
                res.setdefault(f"{nm}_{sch}_FA", []).append(float(al[st].mean())); res.setdefault(f"{nm}_{sch}_recall", []).append(float(al[chg & valid].mean()))
        al0, _ = k0(M, site, valid, 0.10)
        res.setdefault("K0_FA", []).append(float(al0[st].mean())); res.setdefault("K0_recall", []).append(float(al0[chg & valid].mean()))
    out[case] = {k: round(float(np.mean(v)), 3) for k, v in res.items()}
    print(case, out[case], flush=True)
json.dump(out, open(os.path.join(ROOT, "results", "design_sim.json"), "w"), indent=1)
