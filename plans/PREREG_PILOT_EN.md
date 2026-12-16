# PREREG_PILOT (English translation): pilot of IDEA_A (plot monitoring with a false-alarm guarantee)

*Translation made on 16 December 2026 of `PREREG_PILOT.md`, which is the binding version (written in Vietnamese and
frozen on 15 December 2026 at 23:22:34 +07; SHA-256 in `PREREG_PILOT.sha256`). The translation adds nothing.*

Written on 15/12/2026, started at 23:22 +07. Frozen by the SHA-256 in `PREREG_PILOT.sha256`. Every change after freezing
is recorded in `../DEVIATIONS.md`.

## 0. What was seen before writing (not confirmatory results)

- **Data description, no alarm results:**
  - each plot has 22–37 clear dates per year (median 31–33);
  - the wet season (June–October) has almost no images;
  - median plot size 48 pixels.
- **Simulations (`src/selftest.py`, scratch `cap_check*.py`), used to choose rule K4:**
  - K0 is exactly at level α;
  - K2 (monthly Bonferroni) has a false-alarm rate of 0–1.5% at α = 0.10, i.e. very conservative;
  - CuSum and MoSum of `nrt` raise false alarms on 61–64% of white-noise series in their default configuration,
    because of the trend term extrapolated from a one-year history. With `trend=False` this drops to 6–9%;
  - the budget cap with a linear schedule and candidates z ≥ 6 gives a false-alarm rate of 2–5% and a recall of
    0.76–0.94.
- No monitor has yet been run on real NDVI series.

## 1. Data

- `results/series.npz` (sha256 aaad8200…d3d6), built by `src/build_series.py` (sha256 4d751fcd…1ec9).
- 1075 ViCoffee-S2 polygons, 226 dates from 2023 to 2025.
- The NDVI series is the median over pixels whose centre is inside the polygon and whose SCL is 4 or 5. A date counts as
  observed if ≥ 50% of the plot's pixels are clear.
- Site = pid (10 sites). A plot is valid in a season if it has ≥ 5 observations in the history year.

## 2. Seasons

- S24: history 2023, monitoring 2024.
- S25: history 2024, monitoring 2025.

## 3. Evaluation sets

| Set | Definition |
|---|---|
| V (verified stable) | `review == stable_coffee` (185 plots), used for both seasons |
| E24 (main change, S24) | `lost_from_2024` or `temporary_2024` (18) |
| E25 (main change, S25) | `lost_from_2025` (6) |
| E24b (secondary, S24) | `replanted_2023_2024` (20) |

All other plots remain in the unlabelled reference set of their site but are not counted in the metrics.

**Design weights for V:**
- the "screened" stratum (177 polygons, all checked) has weight 1;
- the "control" stratum (100 plots drawn at random from the 898 polygons never screened in any year) has weight
  898/100 = 8.98.

## 4. Monitors

**IDEA_A score:** `drop_cusum` in `src/monitors.py`, κ = 0.5, σ floor 0.01, common component removed with the same-date
median of the site (requires ≥ 5 observed plots). M is the running maximum, g ≡ 1.

| Code | Rule | Type |
|---|---|---|
| K0 | Season end: conformal p of the season-end M against all valid plots of the same site; alarm when p ≤ α | exact, not online |
| **K4 (main)** | Budget cap `capped`: candidate when the robust z of M (against the median and MAD of the valid plots of the same site on the same date, MAD floor 0.5) ≥ 6; linear schedule; B = ⌊α·n_site⌋ | exact, online |
| K4b | As K4 but candidate when M ≥ 5 | exact, online |
| K1 | S25 only: threshold = order statistic ⌈(1−α)(n+1)⌉ of the season-end M of S24 of all valid plots of the same site | approximate, online |
| K2 | Monthly Bonferroni, α/12 | reference |

α ∈ {0.05, 0.10}; **the main α is 0.10**.

**Baselines `nrt` 0.3.0** (`trend=False`, harmonic order and fit method at the defaults of each class):
- CuSum, nominal 0.05;
- MoSum, nominal 0.05;
- EWMA, sensitivity 2;
- CCDC, sensitivity 3, `screen_outliers=None` because only NDVI is available;
- IQR, 1.5.

A plot is alarmed if |process| ≥ boundary on any date of the season (two-sided, as implemented in `nrt`). Plots that
cannot be fitted (mask ≠ 1) are not alarmed and their number is recorded.

**Dry-season NDVI rule** (monitoring form of the ViCoffee QA): alarm if the dry-season NDVI (median January–April) is
< 0.40, or if the anomaly relative to the regional median dropped by > 0.15 relative to the previous year.

## 5. Metrics

- **Weighted false-alarm rate** on V: Σ wᵢaᵢ / Σ wᵢ. 95% CI by stratified bootstrap (5000 replicates, seed 0,
  percentile). Also the unweighted rate per stratum, with a Wilson CI.
- **π̂ per season:** weighted share of decided checked plots that are not `stable_coffee`. Bounds
  [(α−π̂)/(1−π̂), α/(1−π̂)].
- **Recall** on E24 ∪ E25 (24 plots, pooled over the two seasons), with a Wilson CI.
- Median detection date of the detected changes.

## 6. Criteria (set in advance)

- **P1 (the problem is real).** CuSum or MoSum (nominal 0.05) has a lower 95% CI of the weighted false-alarm rate
  > 0.10 (twice the nominal level) in at least one season.
- **P2 (validity).** For K0 and K4 at α = 0.10, in both seasons, the lower 95% CI of the weighted false-alarm rate
  ≤ α/(1−π̂).
- **P3 (usefulness).** Two conditions:
  1. the pooled recall of K4 at α = 0.10 ≥ 0.50;
  2. that recall ≥ (recall of the best baseline among the baselines whose weighted false-alarm rate is ≤ 0.10 in both
     seasons) − 0.15.

  If no baseline meets that condition, compare with an "oracle" baseline: the baseline score is max |process|/boundary,
  with the threshold tuned per season so that its weighted false-alarm rate on V equals that of K4.

**Decision:**
- P1, P2 and P3 all met: write PREREGISTRATION v1 for the main study.
- P1 fails: tell the user. The contribution then reduces to the guarantee and the budget design, and is weaker.
- P2 fails: check exchangeability (Mondrian by plot size), in a second round, recorded as exploratory.
- P3 fails: change the score (NDMI, inner pixels), in a second round, recorded as exploratory.

## 7. Exploratory (declared in advance)

- NDMI score.
- Inner-pixel series.
- K4b.
- One-sided (drop) alarms of the baselines.
- Baselines in their default configuration with a trend term (`trend=True`).
- False-alarm rate per site and per plot size.
- E24b.
- Injection of real plot-loss trajectories into stable plots (detection delay).

## 8. Machine

CPU on the workstation: `OMP_NUM_THREADS=4 nice -n 10 taskset -c 20-27`. Results are written to `results/pilot.json`.
