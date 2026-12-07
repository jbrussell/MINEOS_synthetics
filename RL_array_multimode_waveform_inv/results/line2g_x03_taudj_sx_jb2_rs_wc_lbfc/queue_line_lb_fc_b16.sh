# Three variants of line2g_x03_taudj_sx_jb2_rs_wc (jb2 + restart + width cap, 4 ensembles), run one after another
# once nomelt2g_x03_def has finished:
#  line2g_x03_taudj_sx_jb2_rs_wc_lb    update_ref 'lin_burnin' (lin_updates 3: two linearization updates, then the full update)
#  line2g_x03_taudj_sx_jb2_rs_wc_lbfc  the same with frequency continuation fcont_burn [50 25 0] (low-pass 50 s, 25 s, full band)
#  line16g_x03_taudj_sx_jb2_rs_wc      "true" waveforms with 16 mode branches (ASWMS_line16/, prep_line16_x03.mat; 4 modeled)
cd /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
oct() { nice -n 5 octave --no-gui -q --eval "$1" > "$2" 2>&1; }
export -f oct
until [ -e nomelt2g_x03_def_done ] || ! pgrep -f queue_nomelt2g_x03_def.sh >/dev/null; do sleep 60; done
cp /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/functions/*.m functions/ && cp /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/parameters_RL.m /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/D3_step2_waveform_inv.m /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/D4_step2_plot_results.m . || exit 1
runone() {   # $1 tag, $2 extra options (appended to the struct), $3 data dir, $4 prep file
  t=$1
  [ -f ${t}_done ] && return 0
  P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','noise',0.005,'ckpt_every',25,'nens',4,'aswms_dir','$3','project_tag','$t','prepfile','$4','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','fix_tau',false,'dth_prior',0.01,'dth1_prior',0.01,'update_ref','burnin','pt_start','refT1_TNjitter','smooth_param','vsv_xi','smooth_sig',[2e-4 9e-5],'p_joint',0.4,'joint_mode','both','joint_nT',3,'pt_restart','refT1_TNjitter','pt_restart_joint','carry','joint_wcap',0.1$2); opt.s2_disp_sets = struct('name',{'love_ant_b0','rayleigh_ant_b1','rayleigh_ant_b0'},'wave',{'love','rayleigh','rayleigh'},'branch',{0,1,0},'file',{'ant_love_b0.mat','ant_rayleigh_b1.mat','ant_rayleigh_b0.mat'},'range',{[0.1 10],[0.1 10],[0.1 10]});"
  export P t
  [ -f setup_$t.mat ] || ENSEMBLES="[]" oct "$P D3_step2_waveform_inv" run_$t.setup.log || { echo "$t setup failed"; return 1; }
  seq 1 4 | xargs -P 4 -I{} bash -c '[ -f chain_${t}_$(printf %02d {})_burn.mat ] || BURN_ONLY=1 ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.burn.log'
  seq 1 4 | xargs -P 4 -I{} bash -c '[ -f run_$t.{}.log ] && cp run_$t.{}.log run_$t.{}.$(date +%H%M).log; ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.log'
  oct "$P D4_step2_plot_results" run_$t.plot.log
  touch ${t}_done
}
runone line2g_x03_taudj_sx_jb2_rs_wc_lb ",'update_ref','lin_burnin','lin_updates',3" ASWMS_line/ prep_line2_x03.mat
runone line2g_x03_taudj_sx_jb2_rs_wc_lbfc ",'update_ref','lin_burnin','lin_updates',3,'fcont_burn',[50 25 0]" ASWMS_line/ prep_line2_x03.mat
until [ -e line16_data_done ] || ! pgrep -f make_line16.sh >/dev/null; do sleep 60; done
[ -e line16_data_done ] && runone line16g_x03_taudj_sx_jb2_rs_wc ",'nbranch_data',16" ASWMS_line16/ prep_line16_x03.mat
