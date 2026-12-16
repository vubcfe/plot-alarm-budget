*Copy for reviewers. One or more sentences about the authors' internal working process were removed; the SHA-256 in the hash file refers to the original, unredacted file, which is kept by the authors.*

# Addendum A1: exploratory analyses after the main analysis (written 2026-12-16 00:50:28 +0700, before running them)

Status: **exploratory, post hoc.** None of these
analyses changes H1–H5 or their verdicts; they are reported in the paper as exploratory and labelled as such.

1. **Per-site bounds.** For every site s and season, B_s/(n_s - n_c,s) with B_s = floor(0.1 n_s) on monitored plots.
   Olives: n_c,s = declared changed parcels of the cell. Coffee: n_c,s = pi_hat_s n_s, with pi_hat_s the
   design-weighted share of non-stable plots among the decided plots of the site (same estimator as the pooled pi_hat).
   Report min, median, max over sites. Coffee: one-sided 97.5% Clopper-Pearson upper limit of the never-flagged stratum
   (0 changes in 100) and the pooled bound it implies.
2. **Equal treatment within sites (olives, K4 at alpha = 0.10, kept parcels only).** Mantel-Haenszel odds ratio of being
   alarmed, stratified by cell, 95% CI (Robins-Breslow-Greenland variance), for three binary contrasts:
   (a) smallest vs largest area tercile (global cuts as in H5);
   (b) fewest vs most clear history dates (global tercile cuts of the number of observed history slots);
   (c) parcels within 10 m of a declared changed parcel vs all other kept parcels (polygon distance in EPSG:3763).
   Reading fixed now: CI inside [0.67, 1.5] = "similar treatment"; CI excluding 1 = "differs"; otherwise "inconclusive".
   Same three contrasts for normalised CuSum (nominal) as a comparison. Coffee: report the unweighted counts per area
   tercile and season only (too few plots for a test).
3. **Ties.** Count, per site and date, K4 candidates (Z >= 6) with tied Z, in both data sets.
4. **K2 arithmetic.** Number of sites with floor(alpha n_s / J) = 0, where K2 cannot alarm.

Script: src/addendum_a1.py; output results/addendum_a1.json.
