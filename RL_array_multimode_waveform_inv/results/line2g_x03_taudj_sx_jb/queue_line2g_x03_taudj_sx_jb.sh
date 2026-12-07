#!/bin/bash
# line2g_x03_taudj_sx_jb: line2g_x03_taudj_sx (line geometry, tau sampled, x03 reference, ambient-noise dispersion
# sets, 10 ensembles, smooth_param 'vsv_xi' [2e-4 9e-5], start 'refT1_TNjitter') plus the learned joint Vsv + xi move
# ('p_joint' 0.4; joint_move.m) with joint_mode 'both' (covariance directions + the sampler's own local Hessian
# trade-off directions) and joint_nT 3 (covariance learned from the 3 coolest temperatures pooled).
# Waits for nomelt2g_x03_taudj_sx_jm to free the cores. Functions in the work dir are the current repository ones.
# 10 ensembles on 4 cores: all burn-ins first (BURN_ONLY=1), then the reference update and sampling.
cd /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=line2g_x03_taudj_sx_jb
P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','noise',0.005,'ckpt_every',25,'nens',10,'aswms_dir','ASWMS_line/','project_tag','$t','prepfile','prep_line2_x03.mat','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','fix_tau',false,'dth_prior',0.01,'dth1_prior',0.01,'update_ref','burnin','pt_start','refT1_TNjitter','smooth_param','vsv_xi','smooth_sig',[2e-4 9e-5],'p_joint',0.4,'joint_mode','both','joint_nT',3); opt.s2_disp_sets = struct('name',{'love_ant_b0','rayleigh_ant_b1','rayleigh_ant_b0'},'wave',{'love','rayleigh','rayleigh'},'branch',{0,1,0},'file',{'ant_love_b0.mat','ant_rayleigh_b1.mat','ant_rayleigh_b0.mat'},'range',{[0.1 10],[0.1 10],[0.1 10]});"
oct() { nice -n 5 octave --no-gui -q --eval "$1" > "$2" 2>&1; }
[ -f ${t}_done ] && exit 0
until [ -f nomelt2g_x03_taudj_sx_jm_done ] || ! pgrep -f queue_nomelt2g_x03_taudj_sx_jm.sh >/dev/null; do sleep 60; done
cp /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/functions/*.m functions/ && cp /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/parameters_RL.m /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/D3_step2_waveform_inv.m /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/D4_step2_plot_results.m . || exit 1
[ -f setup_$t.mat ] || ENSEMBLES="[]" oct "$P D3_step2_waveform_inv" run_$t.setup.log || { echo "$t setup failed"; exit 1; }
export P t; export -f oct
seq 1 10 | xargs -P 4 -I{} bash -c '[ -f chain_${t}_$(printf %02d {})_burn.mat ] || BURN_ONLY=1 ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.burn.log'
seq 1 10 | xargs -P 4 -I{} bash -c '[ -f run_$t.{}.log ] && cp run_$t.{}.log run_$t.{}.$(date +%H%M).log; ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.log'
oct "$P D4_step2_plot_results" run_$t.plot.log
touch ${t}_done
