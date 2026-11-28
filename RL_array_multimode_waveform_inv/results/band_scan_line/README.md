# Frequency-continuation diagnostic (line test, 2j/2k)

Are the separate Love-fundamental groups and the spread between ensembles of tests 2j/2k
(results/line2j, results/line2k) caused by the short periods (cycle skipping), i.e. would a
frequency continuation of the burn-in (long periods first) help?

`band_scan.m`: log L along straight lines in dispersion between the true model and the posterior-mean
dispersion of each 2j/2k ensemble (and between the 2k ensembles), with the accepted updated reference of
2j, on the full band and on data low-passed at 40 s and 30 s (cos^2 taper to 1.3 fc; data and operator
filtered alike as in nuis_relin_band.m). At each point the nuisance point (tau, dth, B) is refitted on the
same band by NGN Gauss-Newton steps from the reference fit (`band_L.m`); noise sigma/rho = medians of 2j.
`band_scan2.m`: the same for selected lines (PAIRS) with more steps; `band_plot.m` -> band_scan.png.

Ensemble means, Love fundamental at 16 s vs truth: 2j +0.20/+1.53/+0.79/+0.80 %, 2k +0.85/+0.67/+1.12/+0.32 %.

Results
* NGN = 4 (band_scan_ngn4.log, all 14 lines): long periods (40 s, 30 s): the truth is the maximum of every
  truth->ensemble line, no barriers; full band: the maximum 30-50 % of the way toward the ensembles. Part of
  that was an unconverged nuisance fit:
* NGN = 12 (4 lines, band_scan.png): full band: the maximum at or next to the truth (t 0-0.2), but the curve
  is ROUGH: dips of 100-200 in log L between neighbouring points (t step 0.1), small barriers of 25 and 91
  on truth->2k_E2/E3; along the 2k lines log L stays within ~100-300 of the truth out to t ~0.6-0.9, i.e. a
  wide, flat, rough plateau. Low-passed at 40 s / 30 s: smooth, single maximum at the truth on every line,
  no barriers (the lines are flatter: the long periods constrain the differences between ensembles weakly).
* Between the 2k ensembles (NGN 4): full band changes of 400-730, low-passed only 0-260: the ensembles
  differ mainly in what the short periods see.

Reading: the long-period likelihood is smooth and peaks at the truth; the roughness that can trap T = 1
chains (wiggles of 100-200 with the nuisance refitted at each point) comes from the short periods. That is
what a frequency continuation of the burn-in addresses (start on the smooth long-period surface, add the
short periods in stages). It does not remove the flat plateau of the full band, which is posterior width,
not a sampling problem. Caveat: part of the full-band roughness may be the point-by-point nuisance refit
(Gauss-Newton from the reference fit at each point lands on slightly different tau solutions); the chains
carry their nuisance point along continuously.
