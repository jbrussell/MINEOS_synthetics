#!/bin/bash
# Line test 2g + Love ambient-noise phase velocities (fundamental, 5/6/7 s; synthetic from the true model,
# 0.2 % errors and noise (seed 1; line2g_ant had 0.5 %) as a step-2 dispersion data set with its own MINEOS kernels.
# Otherwise the exact 2g options (4 ensembles). Resumes from checkpoints when rerun.
cd /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=line2g_ant2
P="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','noise',0.005,'ckpt_every',25,'nens',4,'aswms_dir','ASWMS_line/','project_tag','$t','prepfile','prep_line2.mat','fix_tau',true,'dth_prior',0.01,'dth1_prior',0.01,'update_ref','burnin'); opt.s2_disp_sets = struct('name','love_ant','wave','love','branch',0,'periods',[5 6 7],'cstd',0.002,'noise',true,'seed',1);"
[ -f ${t}_done ] && exit 0
[ -f setup_$t.mat ] || env ENSEMBLES="[]" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_$t.setup.log 2>&1 || { echo "$t setup failed"; exit 1; }
for c in 1 2 3 4; do
  [ -f run_$t.$c.log ] && cp run_$t.$c.log run_$t.$c.$(date +%H%M).log
  env ENSEMBLES="$c" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_$t.$c.log 2>&1 &
done
wait
nice -n 5 octave --no-gui -q --eval "$P D4_step2_plot_results" > run_$t.plot.log 2>&1
touch ${t}_done
