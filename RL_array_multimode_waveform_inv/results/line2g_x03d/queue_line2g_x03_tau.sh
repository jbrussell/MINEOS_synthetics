#!/bin/bash
# line2g_x03 with tau sampled (fix_tau false): reference from the x03 step-1 model (prep_line2_x03.mat), otherwise the
# exact line2g_x03 options (4 ensembles, update_ref 'burnin', dth priors 0.01). Starts after queue_line2g_x03de.sh.
cd <work dir>/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
until [ -f <scratch>/x03de_done ]; do sleep 60; done
t=line2g_x03_tau
P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','noise',0.005,'ckpt_every',25,'nens',4,'aswms_dir','ASWMS_line/','project_tag','$t','prepfile','prep_line2_x03.mat','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','fix_tau',false,'dth_prior',0.01,'dth1_prior',0.01,'update_ref','burnin');"
[ -f ${t}_done ] && exit 0
[ -f setup_$t.mat ] || env ENSEMBLES="[]" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_$t.setup.log 2>&1 || { echo "$t setup failed"; exit 1; }
for c in 1 2 3 4; do
  [ -f run_$t.$c.log ] && cp run_$t.$c.log run_$t.$c.$(date +%H%M).log
  env ENSEMBLES="$c" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_$t.$c.log 2>&1 &
done
wait
nice -n 5 octave --no-gui -q --eval "$P D4_step2_plot_results" > run_$t.plot.log 2>&1
touch ${t}_done
