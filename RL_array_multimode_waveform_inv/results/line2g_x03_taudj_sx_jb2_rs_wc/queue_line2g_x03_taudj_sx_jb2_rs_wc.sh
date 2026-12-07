# line2g_x03_taudj_sx_jb2_rs_wc: line2g_x03_taudj_sx_jb2_rs (x03 step 1 with Rayleigh + Love + ambient noise, ambient-noise dispersion in
# step 2, joint move, restart with a second burn-in in which the joint move keeps learning, 4 ensembles) with the
# joint-move width cap joint_wcap 0.1 (commit 0ea500b). Same seeds. Started directly (the uncapped run was stopped).
cd /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=line2g_x03_taudj_sx_jb2_rs_wc
P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','noise',0.005,'ckpt_every',25,'nens',4,'aswms_dir','ASWMS_line/','project_tag','$t','prepfile','prep_line2_x03.mat','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','fix_tau',false,'dth_prior',0.01,'dth1_prior',0.01,'update_ref','burnin','pt_start','refT1_TNjitter','smooth_param','vsv_xi','smooth_sig',[2e-4 9e-5],'p_joint',0.4,'joint_mode','both','joint_nT',3,'pt_restart','refT1_TNjitter','pt_restart_joint','carry','joint_wcap',0.1); opt.s2_disp_sets = struct('name',{'love_ant_b0','rayleigh_ant_b1','rayleigh_ant_b0'},'wave',{'love','rayleigh','rayleigh'},'branch',{0,1,0},'file',{'ant_love_b0.mat','ant_rayleigh_b1.mat','ant_rayleigh_b0.mat'},'range',{[0.1 10],[0.1 10],[0.1 10]});"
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
