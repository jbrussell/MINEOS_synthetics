#!/bin/bash
# nomelt2g_x03_taudj_sx: line2g_x03_taudj_sx on the original NoMelt data set instead of the station line:
# default NoMelt array and catalogue (stations_nomelt.txt, 16 stations; events_nomelt_2012.cmt) with the waveform
# data of nomelt2l (ASWMS_nomelt/, 17-112 s, noise 0.005), the same three near-nodal events excluded, and
# spec_K 6 / spec_Kt 5 as in nomelt2l (needed for the long Rayleigh paths).
# Arrival angles solved for: dth_prior / dth1_prior at their defaults (5 deg; the line runs held them at 0.01).
# As line2g_x03_taudj_sx: x03 step-1 reference (D2 anew for the NoMelt geometry: prep_nomelt2_x03.mat), tau sampled,
# step-1 ambient-noise dispersion sets (ant_*.mat), 10 ensembles, PT start 'refT1_TNjitter', update_ref 'burnin',
# smooth_param 'vsv_xi' [2e-4 9e-5], xi-toward-1 prior hierarchical (default).
# 10 ensembles on 4 cores: all burn-ins first (BURN_ONLY=1), then the reference update and sampling.
cd <work dir> || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=nomelt2g_x03_taudj_sx
P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('noise',0.005,'ckpt_every',25,'nens',10,'aswms_dir','ASWMS_nomelt/','project_tag','$t','prepfile','prep_nomelt2_x03.mat','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','spec_K',6,'spec_Kt',5,'exclude_events',{{'201210091232A','201204210116A','201203140908A'}},'fix_tau',false,'update_ref','burnin','pt_start','refT1_TNjitter','smooth_param','vsv_xi','smooth_sig',[2e-4 9e-5]); opt.s2_disp_sets = struct('name',{'love_ant_b0','rayleigh_ant_b1','rayleigh_ant_b0'},'wave',{'love','rayleigh','rayleigh'},'branch',{0,1,0},'file',{'ant_love_b0.mat','ant_rayleigh_b1.mat','ant_rayleigh_b0.mat'},'range',{[0.1 10],[0.1 10],[0.1 10]});"
oct() { nice -n 5 octave --no-gui -q --eval "$1" > "$2" 2>&1; }
[ -f ${t}_done ] && exit 0
[ -f prep_nomelt2_x03.mat ] || oct "$P D2_step2_prep_mineos_idagrn" run_$t.prep.log || { echo "$t prep failed"; exit 1; }
[ -f setup_$t.mat ] || ENSEMBLES="[]" oct "$P D3_step2_waveform_inv" run_$t.setup.log || { echo "$t setup failed"; exit 1; }
until [ -f <work dir>/line2g_x03_taudj_sx_truestart_done ]; do sleep 60; done   # after line2g_x03_taudj_sx_truestart
export P t; export -f oct
seq 1 10 | xargs -P 4 -I{} bash -c '[ -f chain_${t}_$(printf %02d {})_burn.mat ] || BURN_ONLY=1 ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.burn.log'
seq 1 10 | xargs -P 4 -I{} bash -c '[ -f run_$t.{}.log ] && cp run_$t.{}.log run_$t.{}.$(date +%H%M).log; ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.log'
oct "$P D4_step2_plot_results" run_$t.plot.log
touch ${t}_done
