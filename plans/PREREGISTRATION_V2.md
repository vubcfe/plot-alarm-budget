# PREREGISTRATION v2: confirmatory replication on Portuguese vineyards (written 2026-12-16 06:50:58 +0700)

Written before any vineyard parcel set, image or series has been built or looked at. Frozen by the SHA-256 in
`PREREGISTRATION_V2.sha256`. Every change after freezing goes to `DEVIATIONS.md`.

**Known at the time of writing:** all coffee and olive results, including the post hoc analyses A1-A3 (one-sided
oracles, the drop score with a label-tuned threshold, precision, site size) and the plan A4. The only vineyard
information seen is the number of parcels declared VINEYARD in 2022 with area >= 0.2 ha (118,999).

## 1. Data

- LPIS Portugal (IFAP, fiboa) declarations of 2021, 2022, 2023 and 2025 (`datasets/lpis_portugal`).
- Parcels declared VINEYARD in 2022 with area >= 0.2 ha, linked to the other years by IoU >= 0.8 (same code as the
  olive set, with the crop name changed).
  - **kept**: VINEYARD in 2021, 2023 and 2025;
  - **changed**: VINEYARD in 2021; in 2023 and 2025 a linked crop that is not VINEYARD and not ambiguous or
    administrative (NA, PERMANENT PASTURES, PASTURE WITH BUSHES, MIXED PERMANENT CULTURES, non-grazable shrub area,
    Headlands of permanent crops - useful area).
- Sites: cells of 5.12 km (EPSG:3763) with >= 1 changed and >= 30 linked parcels. If there are more than 200 such
  cells, 200 are drawn at random (seed 0) before any image is read.
- Images, NDVI and observation rule exactly as for olives: per cell the Sentinel-2 L2A tile with most usable items
  containing the cell; per half month of 2021-2023 the item with the lowest cloud cover (< 70%, no-data < 50%), chosen
  from metadata only; DN - 1000 for processing baseline >= 04.00; parcel NDVI = median over pixels whose centre is in
  the polygon and whose SCL is 4 or 5; a date is observed if >= 50% of the parcel's pixels are clear.
- Season: history 2021, monitoring 2022-2023 (24 months). Monitored parcels: >= 5 observed history dates.
- pi_hat = changed / monitored parcels; pooled bound alpha/(1 - pi_hat).

## 2. Methods (frozen)

- `src/monitors.py` (sha256 963c376e...), the rules of `src/main.py` (sha256 defe46fe...) and the A4 rules of
  `src/rules_extra.py` (its hash is recorded in DEVIATIONS.md before the vineyard series is built).
- Rules: K4 (alpha = 0.10, main), K0, K4b; PD and NQ (A4); K4-Mondrian (A4).
- Baselines: nrt 0.3.0 CuSum, MoSum, EWMA, CCDC (least squares), IQR, all trend = False, two-sided as in nrt;
  normalised CuSum and MoSum; oracle thresholds at the FA of K4 (two-sided, as in the main analysis) and the post hoc
  variants (one-sided CuSum, MoSum, EWMA; drop score M with an oracle threshold).
- Injection: steps of 0.15 NDVI (and 90-day declines, secondary) in 5% of the kept monitored parcels of each cell
  (at least one), onset uniform in the first two thirds of the season, 20 draws (seeds 0-19), detection only at or
  after onset; oracle thresholds reset on the non-injected kept parcels of each draw.
- Intervals: bootstrap over cells, 5000 replicates, seed 0, percentile.

## 3. Confirmatory hypotheses (vineyards)

| # | Hypothesis | Criterion |
|---|---|---|
| V1 | Nominal monitors exceed their level | lower 97.5% CI of FA of CuSum or MoSum (nominal 0.05) on kept parcels > 0.10 |
| V2 | A label-free per-date rule without budget does not hold the level | lower 97.5% CI of FA of PD > alpha/(1 - pi_hat) |
| V3 | A label-free neighbour-quantile rule does not hold the level | lower 97.5% CI of FA of NQ > alpha/(1 - pi_hat) |
| V4 | K4 is not worse than the best two-sided oracle on declared changes | lower 95% CI of recall(K4) - recall(best oracle) > -0.10 |
| V5 | K4 is not worse than the best two-sided oracle on injected drops | lower 95% CI of power(K4) - power(best oracle) at a 0.15 step > -0.10 |
| V6 | K4 treats small and large parcels of a cell alike | 95% CI of the Mantel-Haenszel odds ratio (alarm, smallest vs largest area tercile of kept parcels, stratified by cell) inside [0.67, 1.5] |

**Secondary (reported, no criterion):** FA and recall of all rules and baselines; per-cell bounds; precision (alarms on
declared changes); the cost of needing no labels (power of the drop score with an oracle threshold minus that of K4);
one-sided oracles; K4-Mondrian FA by tercile; recall by destination crop.

**Decision:** every outcome is reported. V2 or V3 not met: a label-free alternative held the level here, and the
advantage of the budget reduces to its guarantee. V4 or V5 not met: report the cost in detection. V6 not met: report
unequal treatment by parcel size.

## 4. Machine

Workstation CPU, <= 4 threads, cores 20-27, nice. Outputs `results/vine_*.json`.
