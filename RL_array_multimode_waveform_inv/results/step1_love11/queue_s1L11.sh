#!/bin/bash
# D1 Bayesian dispersion + Love 5-7 s, 11 periods evenly spaced in frequency (0.5 %, noise seed 1), xi sampled with the step-2 xi prior; three variants:
#   s1L11_h   : hierarchical xi prior strength (xi_ref_hier, default) and sampled Love error multiplier
#   s1L11_f1  : as s1L11_h, Love error multiplier fixed at 1
#   s1L11_x03 : fixed xi prior strength xi_ref_sig = 0.03 (xi_ref_hier false), Love multiplier sampled
cd /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
run() { t=$1; extra=$2; lr=$3
  P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('s1_file','step1_$t.mat','s1_final','RLinv_step1_$t','s1_work','RLinv_s1_work_$t','s1_start','RLinv_pa5iso_$t','s1b_outdir','figs_step1_$t','s1b_nit',10000,'s1b_burn',5000 $extra); opt.s1b_love = struct('periods',1./linspace(1/7,1/5,11),'cstd',0.005,'noise',true,'seed',1 $lr);"
  [ -f step1_$t.mat ] || nice -n 5 octave --no-gui -q --eval "$P D1_step1_Bayesian_disp" > run_$t.log 2>&1
}
run s1L11_h "" "" &
sleep 20; run s1L11_f1 "" ",'range',[1 1]" &
sleep 20; run s1L11_x03 ",'xi_ref_hier',false,'xi_ref_sig',0.03" "" &
wait; touch /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/s1L11_done
