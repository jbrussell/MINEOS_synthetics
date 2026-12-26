Ridge check, NoMelt geometry: per-ensemble xi and Vsv trade-off of nomelt2g_x03_def_lb (lin_burnin, 4 ensembles)
Script ridge_check_nomelt.m (run from the work directory); figures ridge_nomelt_xi.png, ridge_nomelt_vsv.png;
table ridge_nomelt.txt (ens, gap, xi band means 7-60/60-160/160-250/250-350 km, Vsv band means).
Earlier NoMelt runs appear as run means only (grey open markers; values from results/nomelt2g_x03_def/README.txt),
since their chain files are not kept.

Per ensemble (error = ensemble mean - true, bands 7-60 / 60-160 / 160-250 / 250-350 km; gap = log L(true) - median log L):
  xi   ens 1: -0.012 -0.017 +0.034 +0.013  mean|err| 0.021  gap 5628
       ens 2: -0.023 -0.026 +0.050 -0.021  mean|err| 0.033  gap 5339
       ens 3: -0.008 -0.010 +0.027 +0.012  mean|err| 0.015  gap 5673
       ens 4: -0.001 -0.020 +0.019 +0.004  mean|err| 0.013  gap 5388
  Vsv  ens 1: -0.019 -0.000 -0.010 -0.007  mean|err| 0.010
       ens 2: -0.033 -0.008 +0.026 +0.016  mean|err| 0.022
       ens 3: -0.019 +0.002 -0.016 -0.010  mean|err| 0.012
       ens 4: -0.014 -0.007 -0.017 +0.021  mean|err| 0.013

Reading: the four ensembles lie on the same shallow-low / deep-high xi ridge as every earlier run (line and NoMelt),
spread from ens 2 (-0.023 / +0.050, where taudj_sx_jm sat) to ens 4 (-0.001 / +0.019, closest to the truth). Ens 2 is
the outlier that drives the high xi R-hat: an oscillating profile (xi 1.03 at 60 km, 1.08 at 180 km, 0.97 at 270 km)
with a compensating Vsv error (shallow -0.033, deep +0.026); the other three are smooth and close together. The fit
does not separate them: all gaps are 5,340-5,670, ens 2 fitting as well as the best. Three of four ensembles have Vsv
band errors of 0.010-0.013, better than any earlier NoMelt run mean (0.018-0.029).
