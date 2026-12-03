#!/bin/bash
# Line test 2g from the Love + Rayleigh ambient-noise step-1 model (step1_s1AN_x03: Bayesian dispersion step 1 with
# Love 5-7 s, Rayleigh 1st overtone 5-10 s and fundamental 13-20 s, xi sampled with a fixed xi prior 0.03; its card
# carries xi). D2 anew with that reference (prep_line2_x03.mat), then D3 with the exact 2g options (4 ensembles,
# no step-2 dispersion sets) and D4. Resumes from checkpoints when rerun.
cd <work dir>/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=line2g_x03
P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','noise',0.005,'ckpt_every',25,'nens',4,'aswms_dir','ASWMS_line/','project_tag','$t','prepfile','prep_line2_x03.mat','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','fix_tau',true,'dth_prior',0.01,'dth1_prior',0.01,'update_ref','burnin');"
[ -f ${t}_done ] && exit 0
[ -f prep_line2_x03.mat ] || nice -n 5 octave --no-gui -q --eval "$P D2_step2_prep_mineos_idagrn" > run_$t.prep.log 2>&1 || { echo "$t prep failed"; exit 1; }
[ -f setup_$t.mat ] || env ENSEMBLES="[]" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_$t.setup.log 2>&1 || { echo "$t setup failed"; exit 1; }
for c in 1 2 3 4; do
  [ -f run_$t.$c.log ] && cp run_$t.$c.log run_$t.$c.$(date +%H%M).log
  env ENSEMBLES="$c" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_$t.$c.log 2>&1 &
done
wait
nice -n 5 octave --no-gui -q --eval "$P D4_step2_plot_results" > run_$t.plot.log 2>&1
touch ${t}_done
