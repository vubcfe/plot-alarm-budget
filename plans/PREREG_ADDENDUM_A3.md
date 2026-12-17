*Copy for reviewers. One or more sentences about the author's internal working process were removed; the SHA-256 in the hash file refers to the original, unredacted file, which is kept by the authors.*

# Addendum A3: further exploratory analyses (written 2026-12-16 06:21:24 +0700, before running them)

Status: **exploratory, post hoc.**  No preregistered verdict
changes. All results are reported as post hoc.

1. **Per-site coffee bound, corrected estimator.** A1 used the global expansion weight 8.98 for control polygons inside
   every site, which is wrong because the controls were drawn from all 898 never-flagged polygons, not by site. New
   estimator: n_c,s = number of *decided* non-stable polygons of site s (all 100 controls were stable), giving
   B_s/(n_s - n_c,s); and an upper version adding the 97.5% Clopper-Pearson upper rate (0.0362) times the number of
   unreviewed never-flagged polygons of the site. Report min/max over sites (deviation D6 replaces the A1 numbers).
2. **One-sided (drop-only) oracle baselines.** For CuSum, MoSum and EWMA, season score = max over monitoring dates of
   the ratio |process|/boundary on dates where the process is negative; oracle threshold matched to the FA of K4 at
   alpha = 0.10 exactly as in the main analysis. (CCDC and IQR have no sign in nrt 0.3.0.)
3. **Same-score ablation.** Season maximum of the K4 score Z (and of M) with an oracle threshold matched to the FA of K4.
   If its recall/power is close to K4's, the gain over the standard monitors comes from the score, and the budget rule
   reaches it without labels.
   Items 2-3 are evaluated (a) on real olive changes (recall, FA, alarms) and (b) on injected drops (step and 90-day ramp,
   delta = 0.15, 5% of carriers, the same 20 draws, seeds 0-19) for both crops, with detection counted only if the
   first crossing is after onset, as in the main analysis. For Z and M the threshold is set on the non-injected stable
   plots of the same draw.
4. **Alarm precision.** Share of alarms that fall on a change: olives (declared changes) for K0, K4, K4b and the oracle
   baselines; coffee (verified losses of the season) for K0 and K4.
5. **Fitted plots.** Number of plots each nrt baseline fitted (trend = False), per season and data set.
6. **Site size (olives).** K4 with sites of 2.56 km (each 5.12 km cell split in four; all parcels kept, so sites with
   fewer than 10 parcels have no budget): FA on kept, recall of declared changes, power on injected steps of 0.15 (same
   20 draws). Cells of 10.24 km cannot be formed because the acquisition dates were chosen per 5.12 km cell.
7. **Timing of coffee losses.** For the 18 losses of 2024 and 6 of 2025: median of y - c(t) over the last three months
   of the history year and over the first two months of the season (descriptive).

Script: src/addendum_a3.py; output results/addendum_a3.json.
