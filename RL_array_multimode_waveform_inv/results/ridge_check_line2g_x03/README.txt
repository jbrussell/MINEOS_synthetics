Ridge check: per-ensemble xi error vs fit, line2g_x03_taudj_sx and its variants
=================================================================================

Question: is the xi underestimate of the line2g_x03_taudj_sx runs (shallow xi too
low, deep xi too high) a trade-off ridge that the chains do not get to the end of,
and do the better-fitting ensembles sit closer to the truth?

Data: the T = 1 chains of the 10 ensembles of each run (50 ensembles):
  sx (smooth_sig [2e-4 9e-5]), sxstrong (4.5e-5), sxweak (1.8e-4),
  sx_noxp (xi-toward-1 prior off), sx_truestart (oracle: started at the true model).
For each ensemble: the median log L of the T = 1 chain over the sampling phase,
and the ensemble-mean xi averaged over the bands 7-60 / 60-160 / 160-250 km
below the seafloor (truth 1.077 / 1.064 / 1.001). Scripts ridge_check.m and
ridge_plot.m (run from the work directory); table ridge_check.txt; figure
ridge_check.png. Check: the sx ensembles average to 1.051 in the shallow band,
as in that run's summary.

Results
-------
1. The ridge is real. Over the 40 non-oracle ensembles, the shallow (7-60 km)
   and deep (160-250 km) xi errors are correlated at r = -0.83 (-0.89 with the
   oracle run): deep error ~ -0.81 x shallow error + 0.014. All 50 ensembles,
   the oracle ones included, lie along one line that ends at the truth. The
   non-oracle ensembles are spread along it, from shallow -0.07 / deep +0.065
   to about -0.01 / +0.02; only two reach the truth end (sxstrong 2 and noxp 1,
   mean |error| 0.011-0.013, as good as the oracle run).
2. The truth end of the ridge is reachable from the ordinary start (those two
   ensembles) but most ensembles stop part of the way along it. The four prior
   settings make no clear difference to where they stop.
3. The fit barely ranks the ensembles. Over the 40 non-oracle ensembles,
   corr(median log L, mean |xi error|) = -0.15; their 10 best-fitting
   ensembles have a mean |error| of 0.022 against 0.025 for all 40. With the
   oracle run included, r = -0.51 and the 10 best fits are 8 oracle ensembles
   and 2 sxstrong ones (mean |error| 0.012). The best-fitting sx ensemble
   (8) is one of the worst in xi (0.033).
4. The sampled noise sigma differs strongly between ensembles at similar log L
   (Love 1.1-4.0, Rayleigh 1.2-4.5 in the chain's units), so the noise and path
   nuisance states (tau, dth, B) also differ between ensembles and dominate the
   log L differences. Median log L is therefore not a clean measure of how well
   the structure fits.

Consequences for the sampling recommendations
---------------------------------------------
- Multi-start with selection by log L is NOT reliable here: the ensemble log L
  is driven more by nuisance and noise states than by xi. Selection would need a
  cleaner fit measure (e.g. log L of each ensemble's mean model at fixed true
  noise sigma, with tau, dth, B re-optimized), which needs new forward runs.
- The targeted fix is a proposal that moves along the ridge: a joint move that
  raises shallow xi and lowers deep xi together (roughly deep = -0.8 x shallow),
  or an adaptive/correlated proposal on the xi control points learned from the
  burn-in. Today every proposal changes one control point.
- More temperatures, frequency continuation and a second burn-in after the
  reference update (options that already exist) may help the chains travel
  further along the ridge, but will be slow if moves stay one point at a time.

Update: block-move run added (line2g_x03_taudj_sx_blk, p_block 0.3; ridge_check2.m, ridge_plot2.m,
ridge_check_blk.png, run 6 in ridge_check.txt). Its ensembles lie on the same ridge at the same place as
taudj_sx (mean shallow error -0.024, deep +0.039; mean |error| 0.024 vs 0.025), with lower chain log L
(median 64394 vs 64871). Over the 50 non-oracle ensembles: corr(shallow error, deep error) = -0.81,
corr(median log L, mean |xi error|) = -0.14. The block moves did not let the chains travel along the ridge.

Update (2026-12-07): all 8 line runs, xi and Vsv (ridge_check3.m, ridge_check3.txt,
ridge_check3_xi.png, ridge_check3_vsv.png)
-----------------------------------------------------------------------------------
Adds blk (block moves), jb (joint Vsv+xi move with the Hessian-width bug) and jb2 (joint move,
fixed), 80 ensembles, and the same figure for Vsv (band means of the ensemble-mean Vsv, km/s).
The fit axis is now the gap log L(true) - median log L of each ensemble: runs with update_ref
'burnin' end with different references, so raw log L values do not compare across runs.
Mean errors per run (7-60 km / 160-250 km; mean |error| over the 3 bands):
                               xi shallow  deep    |err|     Vsv shallow  deep    |err|    gap
  sx                           -0.025   +0.036   0.024     -0.024   +0.013   0.017   1214-2013
  sxstrong                     -0.020   +0.034   0.022     -0.021   +0.010   0.015    966-1780
  sxweak                       -0.030   +0.037   0.026     -0.023   +0.022   0.017   1275-2438
  noxp                         -0.030   +0.039   0.026     -0.027   +0.017   0.018   1258-1837
  truestart (oracle)           -0.005   +0.015   0.011     -0.010   +0.005   0.009    956-1667
  blk                          -0.023   +0.038   0.024     -0.023   +0.004   0.015   1219-1587
  jb                           -0.019   +0.036   0.023     -0.021   -0.003   0.013   1013-1576
  jb2                          -0.009   +0.025   0.015     -0.019   -0.004   0.011    669-1317
- xi: the ridge holds over the 70 non-oracle ensembles (r = -0.81). jb2 is the only non-oracle run
  whose ensembles sit at the truth end, next to the oracle ones; it has the smallest gaps of all
  runs, and across runs the gap now ranks the xi error (r = +0.42).
- Vsv: no comparable ridge (r = -0.26). Every non-oracle run underestimates Vsv at 7-60 km by
  about 0.02 km/s (the smoothed step at 60 km); the joint-move runs remove most of the deep
  (160-250 km) Vsv bias and have the smallest Vsv errors after the oracle run.
- Added line2g_s1R_taudj_sx_jb2 (jb2 with the Rayleigh-only 20-150 s isotropic step 1 and no step-2
  dispersion data, 4 ensembles; red x): xi shallow -0.011 / deep +0.018, mean |err| 0.014, gap 729-1265,
  i.e. the same place on the ridge as jb2; Vsv -0.017 / +0.012, mean |err| 0.017 (as the runs without the
  joint move). With it, xi r = -0.78 over 74 non-oracle ensembles, Vsv r = -0.23.
- Added line2g_s1R_taudj_sx_jb2_rs (the same plus pt_restart with a second burn-in; blue +): xi -0.009 / +0.023,
  mean |err| 0.015; Vsv -0.017 / +0.003, mean |err| 0.011, the deep Vsv bias removed; gap 1,183-1,349.
- Added line2g_x03_taudj_sx_jb2_rs_wc (jb2 with 4 ensembles + restart + width cap 0.1; orange o): xi -0.007 /
  +0.016, mean |err| 0.011; Vsv -0.017 / +0.010, 0.012; gap 1,021-1,442 (jb2's first 4 ensembles: xi -0.006 /
  +0.016, 0.011; Vsv -0.016 / +0.004, 0.009; gap 669-888).
- Added line2g_x03_taudj_sx_jb2_rs_wc_lb (the same with update_ref lin_burnin; brown square): xi -0.007 / +0.017,
  mean |err| 0.010; Vsv -0.018 / +0.006, 0.010; gap 829-1,265.
- Added line2g_x03_taudj_sx_jb2_rs_wc_lbfc (+ fcont_burn [50 25 0]; grey diamond): xi -0.004 / +0.020, mean |err|
  0.011; Vsv -0.018 / +0.001, 0.009; gap 1,180-1,253.
