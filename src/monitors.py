"""Monitors used in the pilot of IDEA_A.

All functions take plot-level series y (N, K) with NaN on unobserved dates, the datetime list of the K dates,
index arrays for the history and monitoring parts, and return per-plot results for the monitoring season.
"""
import datetime as dt
import warnings
import numpy as np
import xarray as xr


# ---------------------------------------------------------------- conformal drop-CUSUM (IDEA_A)
def common_shock(y, site, min_obs=5):
    """Same-date median over all plots of the site (symmetric in plots). NaN when < min_obs plots observed."""
    ref = np.full_like(y, np.nan)
    for s in np.unique(site):
        m = site == s
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            med = np.nanmedian(y[m], 0)
        med[np.isfinite(y[m]).sum(0) < min_obs] = np.nan
        ref[m] = med
    return ref


def drop_cusum(y, site, hist, mon, kappa=0.5, sigma_floor=0.01, min_hist=5, shock=True):
    """Running maximum of a one-sided CUSUM of standardised drops, per plot, over the monitoring dates.

    Returns M (N, len(mon)) running max, valid (N,) plots with >= min_hist history observations.
    """
    yt = y - common_shock(y, site) if shock else y.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mu = np.nanmedian(yt[:, hist], 1)
        sig = 1.4826 * np.nanmedian(np.abs(yt[:, hist] - mu[:, None]), 1)
    sig = np.maximum(sig, sigma_floor)
    valid = np.isfinite(yt[:, hist]).sum(1) >= min_hist
    e = (mu[:, None] - yt[:, mon]) / sig[:, None]
    e = np.where(np.isfinite(e), e, 0.0)  # unobserved date: e = 0, so the CUSUM decays by kappa
    C = np.zeros(len(y)); out = np.zeros((len(y), len(mon)))
    for k in range(len(mon)):
        C = np.maximum(0.0, C + e[:, k] - kappa)
        out[:, k] = C
    return np.maximum.accumulate(out, 1), valid


def conformal_p(stat, site, valid):
    """p_i = (1 + #{j != i in site, valid: stat_j >= stat_i}) / (n_site_valid + 0); n counts i itself."""
    p = np.full(len(stat), np.nan)
    for s in np.unique(site):
        m = np.where((site == s) & valid)[0]
        v = stat[m]
        ge = (v[None, :] >= v[:, None]).sum(1)  # includes self
        p[m] = ge / len(m)  # = (1 + #others >= ) / (n_others + 1)
    return p


def k0(M, site, valid, alpha):
    """Season-end decision with concurrent reference (all valid plots of the site)."""
    p = conformal_p(M[:, -1], site, valid)
    return (p <= alpha) & valid, p


def k2(M, site, valid, alpha, checkpoints):
    """Concurrent reference, alpha spent equally over checkpoints (indices into the monitoring dates)."""
    J = len(checkpoints); alarm = np.zeros(len(M), bool); when = np.full(len(M), -1)
    for j, k in enumerate(checkpoints):
        p = conformal_p(M[:, k], site, valid)
        new = (p <= alpha / J) & valid & ~alarm
        when[new] = k; alarm |= new
    return alarm, when


def k1(M_prev_end, site_prev, valid_prev, M, site, valid, alpha):
    """Threshold from previous-season season-maxima of all valid plots of the same site."""
    alarm = np.zeros(len(M), bool); when = np.full(len(M), -1)
    for s in np.unique(site):
        ref = np.sort(M_prev_end[(site_prev == s) & valid_prev]); n = len(ref)
        r = int(np.ceil((1 - alpha) * (n + 1)))
        c = np.inf if r > n else ref[r - 1]
        m = np.where((site == s) & valid)[0]
        hit = M[m] > c
        alarm[m] = hit.any(1)
        when[m] = np.where(hit.any(1), hit.argmax(1), -1)
    return alarm, when


def robust_z(M, site, valid, mad_floor=0.5):
    """Per site and date: (M - median) / max(1.4826 * MAD, mad_floor) over the valid plots of the site."""
    Z = np.zeros_like(M)
    for s in np.unique(site):
        m = (site == s) & valid
        a = M[m]; med = np.median(a, 0); mad = 1.4826 * np.median(np.abs(a - med), 0)
        Z[m] = (a - med) / np.maximum(mad, mad_floor)
    return Z


def capped(score, site, valid, alpha, h, seed=0, schedule="greedy"):
    """Budget-capped online monitor (K4).

    score (N, K) running statistic (non-decreasing not required). A plot becomes a candidate at date k when
    score >= h. Per site, at most B = floor(alpha * n_site_valid) plots are alarmed in the season; when candidates
    exceed the remaining budget, larger scores first, ties broken by a random permutation (symmetric rule).
    schedule 'linear' caps the cumulative alarms at ceil(B * (k+1) / K) by date k.
    Guarantee: P(a stable plot is alarmed) <= B / n_stable for any score and any temporal dependence, if stable
    plots of the site are exchangeable.
    """
    rng = np.random.default_rng(seed)
    N, K = score.shape
    alarm = np.zeros(N, bool); when = np.full(N, -1)
    for s in np.unique(site):
        m = np.where((site == s) & valid)[0]
        B = int(np.floor(alpha * len(m))); used = 0
        tie = rng.permutation(len(m))
        for k in range(K):
            cap = B if schedule == "greedy" else int(np.ceil(B * (k + 1) / K))
            if used >= cap:
                continue
            cand = [j for j in range(len(m)) if not alarm[m[j]] and score[m[j], k] >= h]
            if not cand:
                continue
            cand.sort(key=lambda j: (-score[m[j], k], tie[j]))
            for j in cand[: cap - used]:
                alarm[m[j]] = True; when[m[j]] = k
            used = int(alarm[m].sum())
    return alarm, when


# ---------------------------------------------------------------- dry-season rule (dataset QA, monitoring form)
def dry_rule(y, dates, year, prev):
    """Flag in `year` if plot dry NDVI (median Jan-Apr) < 0.40, or its anomaly to the regional median dropped by > 0.15
    relative to the previous year."""
    yr = np.array([d.year for d in dates]); mo = np.array([d.month for d in dates])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dy = np.nanmedian(y[:, (yr == year) & (mo <= 4)], 1)
        dp = np.nanmedian(y[:, (yr == prev) & (mo <= 4)], 1)
    ay, ap = dy - np.nanmedian(dy), dp - np.nanmedian(dp)
    return (dy < 0.40) | ((ap - ay) > 0.15)


# ---------------------------------------------------------------- nrt monitors (default configurations)
def _fit_nrt(mon_obj, name, da, cfg):
    if name == "ccdc":
        # CCDC-stable needs a trend term; with trend=False fall back to OLS (DEVIATIONS.md D2)
        mon_obj.fit(da, method="CCDC-stable" if cfg.get("trend", True) else "OLS", screen_outliers=None)
    else:
        mon_obj.fit(da)


def run_nrt(name, y, dates, hist, mon, **cfg):
    """Fit on history, monitor each monitoring date without stopping (update_mask=False).

    Returns ratio (N, len(mon)) = |process| / boundary, sign (N, len(mon)) of process, ok (N,) fitted plots.
    Default alarm: ratio >= 1 at some date (equivalent to nrt's first boundary crossing).
    """
    from nrt.monitor.cusum import CuSum
    from nrt.monitor.mosum import MoSum
    from nrt.monitor.ewma import EWMA
    from nrt.monitor.ccdc import CCDC
    from nrt.monitor.iqr import IQR
    N = len(y)
    t_h = [dates[i] for i in hist]
    da = xr.DataArray(y[:, hist].T[:, None, :].astype("f8"), dims=("time", "y", "x"),
                      coords={"time": np.array(t_h, dtype="datetime64[ns]"), "y": [0.0], "x": np.arange(N, dtype="f8")})
    cls = dict(cusum=CuSum, mosum=MoSum, ewma=EWMA, ccdc=CCDC, iqr=IQR)[name]
    mon_obj = cls(update_mask=False, **cfg)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            _fit_nrt(mon_obj, name, da, cfg)
        except ValueError as e:  # nrt refuses a group in which no series has enough history (DEVIATIONS.md D3)
            if "sufficient" not in str(e):
                raise
            return np.zeros((N, len(mon))), np.zeros((N, len(mon))), np.zeros(N, bool)
    ok = (mon_obj.mask == 1)[0].copy()
    ratio = np.zeros((N, len(mon))); sign = np.zeros((N, len(mon)))
    for j, k in enumerate(mon):
        d = dates[k]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            mon_obj.monitor(y[:, k][None, :].astype("f8"), dt.datetime(d.year, d.month, d.day))
        proc = np.asarray(mon_obj.process, dtype="f8")[0] if np.ndim(mon_obj.process) else np.full(N, float(mon_obj.process))
        bnd = mon_obj.boundary
        bnd = np.asarray(bnd, dtype="f8")[0] if np.ndim(bnd) == 2 else np.broadcast_to(np.asarray(bnd, "f8"), (N,))
        with np.errstate(all="ignore"):
            ratio[:, j] = np.where(ok, np.abs(proc) / bnd, 0.0)
        sign[:, j] = np.sign(proc)
    ratio = np.nan_to_num(ratio, nan=0.0, posinf=0.0)
    return ratio, sign, ok
