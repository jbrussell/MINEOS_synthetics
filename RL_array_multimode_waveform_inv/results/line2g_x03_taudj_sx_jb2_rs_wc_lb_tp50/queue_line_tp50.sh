# Test 2: best line setup (current defaults: joint move, restart, width cap, lin_burnin; 4 ensembles) with a wider
# time-shift prior, tau_prior 50 s (default 15). Rebuilds the line data (A0-A3, ASWMS_line/) and the step-2 prep first.
cd <scratch>/work/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PATH=<scratch>/work/FORTRAN/bin:$PATH
B="graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','aswms_dir','ASWMS_line/','noise',0.005,'ckpt_every',25"
t=line2g_x03_taudj_sx_jb2_rs_wc_lb_tp50
P="$B,'nens',4,'project_tag','$t','prepfile','prep_line2_x03.mat','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','fix_tau',false,'dth_prior',0.01,'dth1_prior',0.01,'tau_prior',50); opt.s2_disp_sets = struct('name',{'love_ant_b0','rayleigh_ant_b1','rayleigh_ant_b0'},'wave',{'love','rayleigh','rayleigh'},'branch',{0,1,0},'file',{'ant_love_b0.mat','ant_rayleigh_b1.mat','ant_rayleigh_b0.mat'},'range',{[0.1 10],[0.1 10],[0.1 10]});"
oct() { nice -n 5 octave-cli --no-gui -q --eval "$1" > "$2" 2>&1; }
[ -f ${t}_done ] && exit 0
if [ ! -f ASWMS_line/winpara_done ]; then
  oct "$B); A0_synth_make_sac_data; A1_sac2eventmat; A2_cleanup_events; A3_run_autowinpick" run_line.data.log || { echo "data failed"; exit 1; }
  touch ASWMS_line/winpara_done
fi
[ -f prep_line2_x03.mat ] || oct "$P D2_step2_prep_mineos_idagrn" run_line2_x03.prep.log || { echo "prep failed"; exit 1; }
[ -f setup_$t.mat ] || ENSEMBLES="[]" oct "$P D3_step2_waveform_inv" run_$t.setup.log || { echo "$t setup failed"; exit 1; }
export P t; export -f oct
seq 1 4 | xargs -P 4 -I{} bash -c '[ -f chain_${t}_$(printf %02d {})_burn.mat ] || BURN_ONLY=1 ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.burn.log'
seq 1 4 | xargs -P 4 -I{} bash -c '[ -f run_$t.{}.log ] && cp run_$t.{}.log run_$t.{}.$(date +%H%M).log; ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.log'
ls chain_${t}_0?.mat | wc -l | grep -q 4 && oct "$P D4_step2_plot_results" run_$t.plot.log
touch ${t}_done
