D7 dispersion-only tests on the 2p setup (setup_line2p.mat: Love 17-112 s, Rayleigh 17-170 s, 12 dispersion nodes,
model space / priors / linearization of line2p). Run script: queue_d7_2p.sh. 4 chains x 10000 it (burn 5000) each.
Purpose: why shallow xi (7-60 km, true 1.077) is low and ensemble-dependent (0.96-1.045) in the 2p waveform runs.
  a  exact true dispersion, 0.25 %, setup priors (smooth_sig 2e-4):  lin 1.066 [1.056-1.075], mineos 1.066 [1.054-1.078]
  b  mineos, 0.25 %, smooth_sig 1e-3 (5x weaker):                     1.066 [1.055-1.082]
  c  mineos, per-period precision of the 2p waveform posterior:       1.053 [1.019-1.073] (chain means 1.026-1.068;
     final log L per chain -62 to -236, i.e. two chains not converged)
Reading: the parameterization + linearization cost about 0.01 in shallow xi and the smoothness prior has no effect.
With the dispersion precision the waveforms deliver, shallow xi stays above about 1.02. The lowest-xi waveform
ensembles (0.96-0.97) are therefore not explained by dispersion resolution: they come from the waveform/nuisance
part (time shifts and B absorbing part of the dispersion signal) or from unconverged ensembles.
(c assumes independent errors per period and branch; the waveform posterior's errors are correlated.)
