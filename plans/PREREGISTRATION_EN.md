# PREREGISTRATION v1 (English translation): main study of IDEA_A

*Translation made on 16 December 2026 of `PREREGISTRATION.md`, which is the binding version (written in Vietnamese and
frozen on 15 December 2026 at 23:38:20 +07; SHA-256 in `PREREGISTRATION.sha256`). The translation adds nothing.*

Written on 15/12/2026, after the pilot (`ideation/PREREG_PILOT.md`, `results/pilot.json`; the pilot met P1, P2 and P3).
Frozen by the SHA-256 and time in `PREREGISTRATION.sha256`. Every change after freezing is recorded in `DEVIATIONS.md`.

**Known at the time of writing:**
- All pilot results on coffee.
- Portuguese metadata: 197 cells, 30,981 parcels, 308 parcels that changed crop, 63–71 dates per cell. A test read of
  24 image jobs (one cell) was run to check the geometry: the pixel count equals 0.996 times the expected area, median
  NDVI about 0.3.
- The image downloader is running, but no per-parcel series has been built and no metric has been computed on the
  Portuguese data.
- The injection experiment, the normalised baselines and the BH lists have not been run on any data.

## 1. Data

**Coffee (ViCoffee-S2):** as in PREREG_PILOT sections 1–3. Two seasons S24, S25; weighted set V; E24, E25.

**Portuguese olives (PT):**
- Source set: `candidates.parquet` from `journals/vlm_alert_triage_26_16/ext_lpis`, built on 02/11/2026 from the LPIS
  declarations (IFAP, fiboa) of 2021, 2022, 2023 and 2025. Contains parcels declared as olive in 2022 with an area
  ≥ 0.2 ha.
  - **kept**: olive in all four years;
  - **changed**: olive in 2021 and 2022, another crop (not an administrative class) in 2023 and 2025;
  - every link between years requires IoU ≥ 0.8.
- Site: 5.12 km cell in EPSG:3763 with ≥ 1 changed parcel and ≥ 30 parcels (`src/pt_prepare.py`). Result: 197 cells,
  30,673 kept parcels, 308 changed parcels.
- Imagery: Sentinel-2 L2A from the Planetary Computer, one MGRS tile per cell. In each half month of 2021–2023, the
  date with the lowest cloud cover (cloud < 70%, nodata < 50%), chosen from metadata only.
- NDVI: median over pixels whose centre is inside the polygon and whose SCL is 4 or 5. DN − 1000 when the processing
  baseline is ≥ 04.00. A date counts as observed if ≥ 50% of the parcel's pixels are clear (`src/pt_fetch.py`).
- Season: history 2021, monitoring 2022–2023 (one 24-month season, because the change of crop lies between the spring
  2022 and spring 2023 declarations).
- V_PT = kept, E_PT = changed. A parcel is valid if it has ≥ 5 observations in the history year.
- π̂_PT = number of changed / number of valid parcels in the selected cells.
- **Limits of declarations:** declarations can lag behind or be purely administrative.
  - Some kept parcels may actually have changed, so the false-alarm rate estimated on V_PT is an upper bound of the
    true one.
  - Some changed parcels may show no visible change, so the estimated recall is a lower bound.

## 2. Methods

Code, parameters and score identical to the pilot (`src/monitors.py`; deviations D1, D2). PT uses the real dates of each
cell; `nrt` runs separately for each cell.

| Code | Description |
|---|---|
| **K4 @0.10 (main)**, K4 @0.05 | budget cap, robust z ≥ 6, linear schedule |
| K0 | season-end conformal p |
| K4b, K2 | secondary. The checkpoints of K2 are the last monitoring date of each month |
| `nrt` baselines | CuSum, MoSum, EWMA, CCDC (OLS), IQR; `trend=False`; two-sided alarms at the nominal threshold; one-sided (drop) version |
| **New: normalised baselines** (Hamunyela 2016 type) | CuSum and MoSum `trend=False` run on the series y − same-date site median (`common_shock`) |
| **New: BH lists** | p of K0, BH pooled over all sites, q ∈ {0.10, 0.20}. Report the number of listed parcels and the FDP (PT has full labels; coffee only on the checked set) |

## 3. Injection (both data sets)

- **Carrier plots:**
  - coffee: valid plots with `review == stable_coffee` or never screened (`sample == ""`);
  - PT: valid kept parcels.
- **Repetitions:** r = 0…19 (seed = r). In each site, draw at random m = max(1, round(0.05 × number of carriers of the
  site)) plots. The onset t₀ is drawn uniformly over the monitoring dates in the first two thirds of the season. Add −δ
  to the NDVI on every observed monitoring date from t₀ on.
- δ ∈ {0.05, 0.10, 0.15, 0.20, 0.30}. Coffee for S24 and S25, PT for one season.
- The main signal shape is a **step**. The secondary shape is a **decline**: linear from 0 to −δ over 90 days from t₀,
  then constant.
- **Recomputation:**
  - K4 @0.10 and K0 @0.10 on the whole injected data set;
  - baselines: rerun only on the injected plots (because the per-plot monitors are independent of each other).
- **Oracle threshold for the baselines:** the score is max |process|/boundary over the season. Setting a threshold c on
  this score is equivalent to an online alarm at the first time |process| ≥ c·boundary, so it remains an online monitor.
  The threshold is set in each repetition so that the false-alarm rate on the non-injected carriers equals the realised
  false-alarm rate of K4 in that repetition. Coffee is weighted as for V. Results at the nominal threshold are reported
  as well.
- **Metrics:**
  - power = share of injected plots alarmed at or after t₀ (an alarm before t₀ does not count as a detection);
  - median delay (days) among the detected plots;
  - false-alarm rate on the non-injected plots.

## 4. Confirmatory hypotheses and criteria

| # | Hypothesis | Criterion |
|---|---|---|
| H1 | The diagnosis replicates on PT | CuSum **or** MoSum (nominal 0.05, `trend=False`) has a lower 97.5% CI of the false-alarm rate on V_PT > 0.10. Bonferroni over 2 methods |
| H2 | Spatial normalisation is not calibration | Normalised CuSum or MoSum has a lower 97.5% CI of the false-alarm rate > 0.10 on PT **and** in at least one coffee season |
| H3 | Usefulness on independent labels (non-inferiority, margin 0.10) | On PT, the lower 95% CI (cluster bootstrap over cells) of the difference [recall of K4 @0.10 on E_PT − highest recall of the oracle baselines at the same false-alarm rate as K4] > −0.10. The "highest" baseline is chosen after seeing the results, so the comparison favours the baselines |
| H4 | Power under injection (non-inferiority, margin 0.10) | At δ = 0.15, step shape, the lower 95% CI of the difference [power of K4 @0.10 − highest power of the oracle baselines] > −0.10, pooled over the 20 repetitions, cluster bootstrap over sites. Must hold on PT **and** on coffee (S24 and S25 pooled) |
| H5 | Equal treatment of parcels (per-parcel guarantee) | On PT, the false-alarm rate of K4 @0.10 on V_PT by area tercile: no tercile has a lower 98.33% CI > α/(1−π̂_PT). Bonferroni over 3 |

**Secondary analysis for H5:** difference in false-alarm rate between the smallest and the largest tercile, with a CI
(a direct check of exchangeability with respect to parcel size). Even at the tercile level, the guarantee α/(1−π)
holds only if exchangeability holds within each stratum.

**Confidence intervals:**
- PT: cluster bootstrap over cells, 5000 replicates, seed 0, percentile.
- Coffee: stratified bootstrap as in the pilot.
- Power under injection: cluster bootstrap over sites on the pooled repetitions.

**Decision:** every outcome will be written up.
- H1 or H2 fails: write that the diagnosis holds only for coffee, or that normalisation suffices on PT.
- H3 or H4 fails: report the cost in detection of a guarantee that needs no labels.
- H5 fails: report the extent of the violation of exchangeability by parcel size and try Mondrian (exploratory).

## 5. Exploratory (declared in advance)

- One-sided alarms of the baselines.
- `trend=True`.
- K4b, K2, K0 @0.05.
- PT recall by destination crop in 2023.
- False-alarm rate per site.
- Area terciles for coffee.
- Detection dates.
- Mondrian by parcel size.
- NDMI for coffee.
- δ other than 0.15.
- Decline shape.
- Injection rate of 10% (only at δ = 0.15).
- Oracle matched to the false-alarm rate α/(1−π̂) instead of that of K4.
- Run time.

## 6. Machine

CPU on the workstation, ≤ 4 threads, cores 20–27, `nice`. Results are written to:
- `results/main_coffee.json`;
- `results/main_pt.json`;
- `results/inject_*.json`.
