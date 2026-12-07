# line2g_s1R_taudj_sx_jb2_rs: line2g_s1R_taudj_sx_jb2 (Rayleigh-only isotropic step 1, no step-2 dispersion, joint move) plus
# pt_restart 'refT1_TNjitter': after the accepted reference update, restart around it with a second burn-in
# (pt_burn2 = pt_burn/2 = 375) in which the joint move keeps learning (pt_restart_joint 'carry'). 4 ensembles.
cd /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=line2g_s1R_taudj_sx_jb2_rs
P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','noise',0.005,'ckpt_every',25,'nens',4,'aswms_dir','ASWMS_line/','project_tag','$t','prepfile','prep_line2.mat','s1_file','step1_result.mat','s1_final','RLinv_step1','refid','RLinv_step1','fix_tau',false,'dth_prior',0.01,'dth1_prior',0.01,'update_ref','burnin','pt_start','refT1_TNjitter','smooth_param','vsv_xi','smooth_sig',[2e-4 9e-5],'p_joint',0.4,'joint_mode','both','joint_nT',3,'pt_restart','refT1_TNjitter','pt_restart_joint','carry'); opt.s2_disp_sets = [];"
oct() { nice -n 5 octave --no-gui -q --eval "$1" > "$2" 2>&1; }
[ -f ${t}_done ] && exit 0
true
cp /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/functions/*.m functions/ && cp /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/parameters_RL.m /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/D3_step2_waveform_inv.m /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/D4_step2_plot_results.m . || exit 1
[ -f setup_$t.mat ] || ENSEMBLES="[]" oct "$P D3_step2_waveform_inv" run_$t.setup.log || { echo "$t setup failed"; exit 1; }
export P t; export -f oct
seq 1 4 | xargs -P 4 -I{} bash -c '[ -f chain_${t}_$(printf %02d {})_burn.mat ] || BURN_ONLY=1 ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.burn.log'
seq 1 4 | xargs -P 4 -I{} bash -c '[ -f run_$t.{}.log ] && cp run_$t.{}.log run_$t.{}.$(date +%H%M).log; ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.log'
oct "$P D4_step2_plot_results" run_$t.plot.log
touch ${t}_done
