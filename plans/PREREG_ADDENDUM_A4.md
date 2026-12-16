# Addendum A4: label-free alternatives to the budget and a Mondrian budget (written 2026-12-16 06:50:24 +0700, before running)

Status: **exploratory, post hoc** on coffee and olives (both already analysed). The same analyses are **confirmatory** on
the new vineyard data set (PREREGISTRATION_V2.md), which has not been built yet.

New rules (code in a new module `src/rules_extra.py`; `src/monitors.py` unchanged):
1. **PD, per-date conformal without budget.** Same drop score M. At each monitoring date t_k, the within-site conformal
   p-value p_i(k) = #{j monitored in site: M_j(t_k) >= M_i(t_k)} / n_s; a plot not yet alarmed is alarmed at the first
   date with p_i(k) <= alpha (alpha = 0.10). No budget, no multiplicity correction. It needs no labels.
2. **NQ, neighbour-quantile rule on normalised NDVI** (in the spirit of the empirical neighbour thresholds of Hamunyela
   et al. 2016; not a replication of their method). Normalised NDVI d_i(t) = y_i(t) - c(t) (c as in the score). At each
   date, q_s(t) = empirical 0.05-quantile of d over the observed monitored plots of the site. A plot is flagged at t if
   d_i(t) < q_s(t), and alarmed at the second consecutive flagged observation of that plot (persistence 2). No labels.
3. **K4-Mondrian.** As K4 (same Z, h = 6, linear schedule), but with a separate budget floor(alpha n_g) for each group
   g = site x area tercile (tercile cuts over all monitored plots of the data set).

Evaluation, as in the main analysis: FA on stable plots (coffee design-weighted, per season; olives cluster bootstrap),
recall of real changes, power on injected steps of 0.15 (5% of carriers, the same 20 draws, seeds 0-19) with detection
only at or after onset. For K4-Mondrian also FA by area tercile.

Script: `src/addendum_a4.py`; output `results/addendum_a4.json`.
