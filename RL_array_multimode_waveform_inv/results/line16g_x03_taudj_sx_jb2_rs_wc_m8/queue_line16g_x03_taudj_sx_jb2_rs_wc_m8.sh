# line16g_x03_taudj_sx_jb2_rs_wc_m8: line16g_x03_taudj_sx_jb2_rs_wc (16-branch "true" data, update_ref 'burnin' + restart + width cap, 4 ensembles)
# but modeling 8 branches (nm 8) instead of 4: new step-2 prep prep_line16_x03_m8.mat (reference synthetics, MINEOS
# tables and kernels for branches 0-7), otherwise identical.
cd /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=line16g_x03_taudj_sx_jb2_rs_wc_m8
P="$(cat /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/P_line16_m8.txt)"
oct() { nice -n 5 octave --no-gui -q --eval "$1" > "$2" 2>&1; }
[ -f ${t}_done ] && exit 0
cp /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/functions/*.m functions/ && cp /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/parameters_RL.m /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/D2_step2_prep_mineos_idagrn.m /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/D3_step2_waveform_inv.m /home/user/MINEOS_synthetics/RL_array_multimode_waveform_inv/D4_step2_plot_results.m . || exit 1
[ -f prep_line16_x03_m8.mat ] || oct "$P D2_step2_prep_mineos_idagrn" run_$t.prep.log || { echo "$t prep failed"; exit 1; }
[ -f setup_$t.mat ] || ENSEMBLES="[]" oct "$P D3_step2_waveform_inv" run_$t.setup.log || { echo "$t setup failed"; exit 1; }
export P t; export -f oct
seq 1 4 | xargs -P 4 -I{} bash -c '[ -f chain_${t}_$(printf %02d {})_burn.mat ] || BURN_ONLY=1 ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.burn.log'
seq 1 4 | xargs -P 4 -I{} bash -c '[ -f run_$t.{}.log ] && cp run_$t.{}.log run_$t.{}.$(date +%H%M).log; ENSEMBLES="{}" oct "$P D3_step2_waveform_inv" run_$t.{}.log'
ls chain_${t}_0?.mat | wc -l | grep -q 4 && oct "$P D4_step2_plot_results" run_$t.plot.log
touch ${t}_done
