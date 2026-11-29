#!/bin/bash
# D7 dispersion-only tests on the 2p setup (setup_line2p.mat: band to 170 s, 12 dispersion nodes), to separate the causes of
# the low shallow xi in the 2p waveform runs. 4 chains x 10000 it (burn 5000) each.
#  a: exact data at 0.25% (lin + mineos), setup priors (smooth_sig 2e-4)  -> parameterization + linearization limit
#  b: mineos data at 0.25%, smooth_sig 1e-3 (5x weaker)                      -> effect of the smoothness prior
#  c: mineos data, per-period precision of the 2p waveform posterior         -> resolution of what the waveforms deliver
S=/tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad
cd $S/work11/RL_array_multimode_waveform_inv || exit 1
H="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('disp_tag','_line2p','disp_nit',10000,'disp_burn',5000"
nice -n 15 octave --no-gui -q --eval "$H,'disp_out','_a'); D7_dispersion_only_test" > run_d7_2p_a.log 2>&1 &
nice -n 15 octave --no-gui -q --eval "$H,'disp_out','_b','disp_cases',{{'mineos'}},'disp_prior_from_opt',true,'smooth_sig',[1e-3 1e-3]); D7_dispersion_only_test" > run_d7_2p_b.log 2>&1 &
nice -n 15 octave --no-gui -q --eval "$H,'disp_out','_c','disp_cases',{{'mineos'}},'disp_sig_from','_line2p'); D7_dispersion_only_test" > run_d7_2p_c.log 2>&1 &
wait
touch d7_2p_done
