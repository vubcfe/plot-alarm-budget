# Addendum A2: site-clustered uncertainty for coffee (written 2026-12-16 06:14:35 +0700, before running it)

Status: **exploratory sensitivity analysis, post hoc.** The preregistered coffee intervals resample plots within the two
sampling strata. Plots of a site share weather and clouds, so the false alarms of a site are dependent. This addendum
recomputes the 95% intervals of the design-weighted false-alarm rate on the 185 verified stable plots by resampling the
10 sites with replacement (5000 replicates, seed 0; design weights unchanged), for CuSum, MoSum, normalised CuSum,
normalised MoSum (nominal 0.05), K0 and K4 at alpha = 0.10, in both seasons. Alarms are those of the main analysis
(K0, K4 and the nominal baselines from results/pilot_plots.npz; normalised baselines as score >= 1 from
results/main_coffee_S??_scores.npz, checked against the CuSum alarms of the pilot).

Reading: H2 (coffee part) is re-read with the lower limit of the clustered interval; the preregistered verdict stays
the one reported, and the clustered result is reported next to it.

Script: src/addendum_a2.py; output results/addendum_a2.json.
