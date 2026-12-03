#!/bin/bash
# D1 Bayesian dispersion + Love 5-7 s (11 periods) + ambient-noise Rayleigh: first overtone (MINEOS branch 1) 5-10 s
# (11 periods) and fundamental mode 13-20 s (8 periods), evenly spaced in frequency, 0.5 % errors + noise (seeds 2, 3);
# xi sampled; three variants as step1_love11:
#   s1AN_h   : hierarchical xi prior strength (xi_ref_hier), all error multipliers sampled
#   s1AN_f1  : as h, Love and ambient-noise Rayleigh error multipliers fixed at 1
#   s1AN_x03 : fixed xi prior strength xi_ref_sig = 0.03, multipliers sampled
cd <work dir>/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
run() { t=$1; extra=$2; lr=$3; post=$4
  P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('s1_file','step1_$t.mat','s1_final','RLinv_step1_$t','s1_work','RLinv_s1_work_$t','s1_start','RLinv_pa5iso_$t','s1b_outdir','figs_step1_$t','s1b_nit',10000,'s1b_burn',5000 $extra); opt.s1b_love = struct('periods',1./linspace(1/7,1/5,11),'cstd',0.005,'noise',true,'seed',1 $lr); source('<scratch>/s1an_common.m'); opt.s1b_rayleigh_an = X; $post"
  [ -f step1_$t.mat ] || nice -n 5 octave --no-gui -q --eval "$P D1_step1_Bayesian_disp" > run_$t.log 2>&1
}
run s1AN_h "" "" "" &
sleep 30; run s1AN_f1 "" ",'range',[1 1]" "[opt.s1b_rayleigh_an.range] = deal([1 1]);" &
sleep 30; run s1AN_x03 ",'xi_ref_hier',false,'xi_ref_sig',0.03" "" "" &
wait; touch <scratch>/s1AN_done
