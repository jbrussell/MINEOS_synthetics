Offline ridge test on the NoMelt end states (nomelt2g_x03_taudj_sx, ensembles 1, 4, 5, 8).

Question: why did the block moves (p_block, line2g_x03_taudj_sx_blk) not move the chains along
the shallow-low / deep-high xi ridge? Candidate reason: the per-record nuisance linearization
(tau, dth, B) is held fixed during a structural move, so a ridge that is flat only with the
nuisance re-fitted looks steep to the sampler.

Method (ridge_offline.m): the ridge direction is the first principal component of the 10
ensemble-mean xi profiles (62 % of the between-ensemble variance; per unit change of the 7-60 km
band mean, 60-160 km -0.26 and 160-250 km -0.78, matching the ridge-check slope -0.81). Each end
state's xi control values are shifted along it by -0.04..+0.06 (7-60 km band mean); Vsv, node
depths, noise and everything else are kept. log L is evaluated with the nuisance linearization
held at the end state's ("fixed", what run_pt_LR.m accepts a structural move on) and after 5
Gauss-Newton re-fits per record ("refit"). Waveform + dispersion terms; 45 s per ensemble.

Result (dL relative to the unshifted state; see ridge_offline_ens*.txt):
  shift of the 7-60 km xi     -0.01            +0.01            +0.02
  ensemble 5  fixed / refit   -483 / -481      -351 / -334      -1528 / -1463
  ensemble 1                  -2457 / -2385    -2338 / -2275    -9395 / -8903
  ensemble 8                  -1347 / -1302    -968 / -872      -4222 / -3855
  ensemble 4                  -1875 / -1859    -1635 / -1582    -6723 / -6401
- Every end state sits at a sharp maximum along the ridge direction: a shift of 0.01 in shallow
  xi costs 350-2,500 log units; dL is close to quadratic (x4 for twice the shift).
- Re-fitting the nuisance recovers only 0.4-10 % of the loss. So the fixed nuisance
  linearization is NOT the reason the block move failed.
- The prior and the dispersion term change by a few units only: the cost is the waveforms.
- Reading: across ensembles the xi errors fall on a ridge, but log L is not flat along that
  straight line. Moving along it with Vsv and the profile shape held fixed is strongly
  penalized, so what lets different ensembles sit at different places on the ridge must be
  compensating changes in Vsv (and the xi profile shape / node layout). With a 1-sigma width
  across this direction of about 0.0003 in xi (ensemble 5), a xi-only block move can only take
  tiny steps; it explores locally but cannot traverse a ridge 0.03-0.09 long.
Next test suggested: repeat with Vsv re-optimized at each shift (profile likelihood along the
ridge); if that is flat, the move needs a joint xi + Vsv direction.
