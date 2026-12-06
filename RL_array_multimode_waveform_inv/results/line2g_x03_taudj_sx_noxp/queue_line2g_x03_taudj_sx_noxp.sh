#!/bin/bash
# line2g_x03_taudj_sx_noxp: line2g_x03_taudj_sx (smooth_param 'vsv_xi', smooth_sig [2e-4 9e-5]) with the prior on
# xi toward 1 OFF (xi_ref_hier false, xi_ref_sig 0): only the uniform ximin-ximax bound on xi remains.
# Run line2g_x03_taudj_sx_noxp: line2g_x03_taudj_sx with the xi-toward-1 prior off (xi_ref_hier false, xi_ref_sig 0)
# line2g_x03d (ant_*.mat) + 10 ensembles + PT start 'refT1_TNjitter' (T = 1 at the reference, hotter
# temperatures at the reference with control points jittered by N(0, [0.05 km/s, 0.02])).
# 10 ensembles on 4 cores: all burn-ins first (BURN_ONLY=1), then the reference update and sampling.
cd <work dir> || exit 1
until [ -f <work dir>/line2g_x03_taudj_sxweak_done ]; do sleep 60; done   # after line2g_x03_taudj_sxweak
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=line2g_x03_taudj_sx_noxp
P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','noise',0.005,'ckpt_every',25,'nens',10,'aswms_dir','ASWMS_line/','project_tag','$t','prepfile','prep_line2_x03.mat','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','fix_tau',false,'dth_prior',0.01,'dth1_prior',0.01,'update_ref','burnin','pt_start','refT1_TNjitter','smooth_param','vsv_xi','smooth_sig',[2e-4 9e-5],'xi_ref_hier',false,'xi_ref_sig',0); opt.s2_disp_sets = struct('name',{'love_ant_b0','rayleigh_ant_b1','rayleigh_ant_b0'},'wave',{'love','rayleigh','rayleigh'},'branch',{0,1,0},'file',{'ant_love_b0.mat','ant_rayleigh_b1.mat','ant_rayleigh_b0.mat'},'range',{[0.1 10],[0.1 10],[0.1 10]});"
oct() { nice -n 5 octave --no-gui -q --eval "$1" > "$2" 2>&1; }
[ -f ${t}_done ] && exit 0
[ -f setup_$t.mat ] || ENSEMBLES="[]" oct "$P D3_step2_waveform_inv" run_$t.setup.log || { echo "$t setup failed"; exit 1; }
export P t; export -f oct
seq 1 10 | xargs -P 4 -I{} bash -c '[ -f chain_${t}_$(printf %02d {})_burn.mat ] || BURN_ONLY=1 ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.burn.log'
seq 1 10 | xargs -P 4 -I{} bash -c '[ -f run_$t.{}.log ] && cp run_$t.{}.log run_$t.{}.$(date +%H%M).log; ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.log'
oct "$P D4_step2_plot_results" run_$t.plot.log
touch ${t}_done
