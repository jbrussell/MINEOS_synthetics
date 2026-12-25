# Test 3: NoMelt geometry with the current defaults (update_ref 'lin_burnin'), otherwise as nomelt2g_x03_def
# (archived data ASWMS_nomelt/ and prep prep_nomelt2_x03.mat; 4 ensembles).
cd <scratch>/work/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PATH=<scratch>/work/FORTRAN/bin:$PATH
t=nomelt2g_x03_def_lb
P="graphics_toolkit('gnuplot'); opt = struct('noise',0.005,'ckpt_every',25,'nens',4,'aswms_dir','ASWMS_nomelt/','project_tag','$t','prepfile','prep_nomelt2_x03.mat','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','spec_K',6,'spec_Kt',5,'exclude_events',{{'201210091232A','201204210116A','201203140908A'}},'fix_tau',false,'update_ref','lin_burnin'); opt.s2_disp_sets = struct('name',{'love_ant_b0','rayleigh_ant_b1','rayleigh_ant_b0'},'wave',{'love','rayleigh','rayleigh'},'branch',{0,1,0},'file',{'ant_love_b0.mat','ant_rayleigh_b1.mat','ant_rayleigh_b0.mat'},'range',{[0.1 10],[0.1 10],[0.1 10]});"
oct() { nice -n 5 octave-cli --no-gui -q --eval "$1" > "$2" 2>&1; }
[ -f ${t}_done ] && exit 0
[ -f setup_$t.mat ] || ENSEMBLES="[]" oct "$P D3_step2_waveform_inv" run_$t.setup.log || { echo "$t setup failed"; exit 1; }
export P t; export -f oct
seq 1 4 | xargs -P 4 -I{} bash -c '[ -f chain_${t}_$(printf %02d {})_burn.mat ] || BURN_ONLY=1 ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.burn.log'
seq 1 4 | xargs -P 4 -I{} bash -c '[ -f run_$t.{}.log ] && cp run_$t.{}.log run_$t.{}.$(date +%H%M).log; ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.log'
ls chain_${t}_0?.mat | wc -l | grep -q 4 && oct "$P D4_step2_plot_results" run_$t.plot.log
touch ${t}_done
