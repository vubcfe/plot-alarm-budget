"""Label-free alternatives to the budget (PREREG_ADDENDUM_A4.md). monitors.py is unchanged.

PD  per-date conformal without budget: alarm at the first monitoring date with within-site p-value of M <= alpha.
NQ  neighbour-quantile rule on normalised NDVI: flag when y - c(t) is below the site's 0.05-quantile at t; alarm at the
    second consecutive flagged observation of the plot.
K4-Mondrian is monitors.capped with the group label site x area tercile in place of the site label.
"""
import warnings
import numpy as np
from monitors import common_shock


def per_date_conformal(M, site, valid, alpha):
    """M (N, K) running drop statistic. p_i(k) = #{j in site, monitored: M_j(k) >= M_i(k)} / n_site (i included)."""
    N, K = M.shape
    alarm = np.zeros(N, bool); when = np.full(N, -1)
    for s in np.unique(site):
        m = np.where((site == s) & valid)[0]; n = len(m)
        if n == 0:
            continue
        for k in range(K):
            v = M[m, k]; sv = np.sort(v)
            ge = n - np.searchsorted(sv, v, side="left")          # number of plots with M >= M_i, i included
            new = (ge / n <= alpha) & ~alarm[m]
            alarm[m[new]] = True; when[m[new]] = k
    return alarm, when


def neighbour_quantile(y, site, valid, mon, q=0.05, persist=2):
    """y (N, T) NDVI with NaN when unobserved; mon: indices of the monitoring dates."""
    d = (y - common_shock(y, site))[:, mon]
    N, K = d.shape
    alarm = np.zeros(N, bool); when = np.full(N, -1)
    for s in np.unique(site):
        m = np.where((site == s) & valid)[0]
        if len(m) == 0:
            continue
        D = d[m]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            qs = np.nanquantile(D, q, axis=0)
        obs = np.isfinite(D) & np.isfinite(qs)[None, :]
        flag = obs & (np.where(obs, D, np.inf) < qs[None, :])
        run = np.zeros(len(m), int); al = np.zeros(len(m), bool); wh = np.full(len(m), -1)
        for k in range(K):
            run = np.where(obs[:, k], np.where(flag[:, k], run + 1, 0), run)   # unobserved dates do not reset
            new = (run >= persist) & ~al
            al[new] = True; wh[new] = k
        alarm[m], when[m] = al, wh
    return alarm, when


def mondrian_groups(site, area, valid):
    """Group label site x area tercile; tercile cuts over all monitored plots of the data set."""
    cuts = np.quantile(area[valid], [1 / 3, 2 / 3]); terc = np.digitize(area, cuts)
    lab = np.array([f"{s}|{t}" for s, t in zip(site, terc)])
    return lab, terc, cuts
