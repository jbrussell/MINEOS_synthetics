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

----------------------------------------------------------------------------------------------
Second test: Vsv re-fitted at each shift (ridge_offline_vs.m, ridge_offline_vs_ens*.txt)
At each xi shift the Vsv control values (top end value and interior points; node depths and the
bottom end fixed) are re-optimized by fminsearch on log L (waveforms + dispersion + prior, the
nuisance held at the end state's), warm-started from the neighbouring shift; then the nuisance is
re-fitted (5 GN updates). dL relative to the unshifted state with Vsv re-fitted:
  shift of the 7-60 km xi    -0.02     -0.01     +0.01     +0.02     +0.04
  ensemble 5                   -32       -12        +3        -6       -49
  ensemble 1                  -256      -104       +67      +119      +255
  ensemble 8                   -30        -2       -10       -51      -201
  ensemble 4                  -130       -58       +37       +51       +14
  (Vsv fixed, for comparison: -122..-9,983 at the same shifts)
- With Vsv allowed to follow, the ridge is nearly flat: tens of log units over +-0.02 in shallow
  xi (100-250 for ensemble 1), against thousands with Vsv fixed. So the ridge is real but runs
  jointly in xi and Vsv; the Vsv changes along it are a few 0.01 km/s, mostly in the deep band
  (e.g. ensemble 1: 160-250 km Vsv 4.475 -> 4.403 km/s for +0.04).
- Ensembles 1 and 4 gain log L moving toward the truth (+255 at +0.04; +51 at +0.02): they are
  not at a local maximum of the profile likelihood, only of the xi-only slice.
- Re-fitting Vsv alone at zero shift gains +122..+428: the end states are not at their own Vsv
  optimum either (Vsv mixes slowly as well).
- Caveats: fminsearch did not always converge (400-560 evaluations at some points), so the
  values are lower bounds with an optimization noise of order 10-30 log units, and a warm start
  can carry on improving the fit, which favours shifts done later (+0.04, -0.02).
Reading: the block move failed because it moved xi alone. A proposal along the ridge must move
xi and Vsv together (a joint direction, e.g. from the burn-in covariance of the Vsv + xi profiles
on a depth grid, adapted during burn-in and frozen before sampling), or follow a xi move with a
quick Vsv re-fit (delayed rejection / conditional update).

----------------------------------------------------------------------------------------------
Third look: the Vsv + xi trade-off from the local Hessian (hess_tradeoff.m, hess_tradeoff_plot.m,
vsv_xi_tradeoff.png, hess_tradeoff_*.mat). joint_move 'hess' (the sampler's local trade-off
calculation, here run on the end states): log-posterior Hessian in 5 linear hat functions of depth
(nodes 7, 93, 179, 264, 350 km) for Vsv and for xi, central differences with steps shrunk to the
quadratic range (about 200 likelihoods, 160 s per state). The figure shows, in this quadratic
approximation, the cheapest way to raise the Moho-60 km mean xi by 0.01:
  ensemble        cost, Vsv adjusting   cost, Vsv fixed
  1                 5.4                  164
  4                12.8                  150
  5                 7.5                  195
  8                 1.2                  179
With Vsv adjusting, xi rises at Moho-100 km and drops at 150-200 km (by 0.03-0.07; deep 160-250 km
mean -0.005..-0.033), and Vsv changes in step with xi below 100 km: about -0.01..-0.02 km/s at
180 km and +0.01..+0.015 km/s at 265 km, with +0.002..+0.003 km/s at the top. With Vsv fixed the
same shallow change costs 150-195 log units and needs large, oscillating deep xi changes. The
zig-zag shapes come from the coarse 5-node basis; the amplitudes are local (quadratic) estimates.
Consistent with the fminsearch profile above (tens of log units per 0.01-0.02 with Vsv re-fitted,
hundreds to thousands with Vsv fixed).
