#!/bin/bash
# Line tests 2g and 2p rerun with 10 ensembles (nens 10), otherwise their exact options (queue_line2g.sh,
# queue_line2p.sh); existing data and prep (prep_line2.mat, prep_line2p.mat), new setups. 2g first, then 2p.
# All 10 ensembles of a run at once, single-threaded BLAS (4 cores; avoids thread oversubscription).
# Resumes from checkpoints (ckpt_every 25) when rerun; finished runs are skipped.
S=/tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad
cd $S/work11/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
H="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','noise',0.005,'ckpt_every',25,'nens',10"
PG="$H,'aswms_dir','ASWMS_line/','project_tag','line2g10','prepfile','prep_line2.mat','fix_tau',true,'dth_prior',0.01,'dth1_prior',0.01,'update_ref','burnin');"
PP="$H,'aswms_dir','ASWMS_line150/','prepfile','prep_line2p.mat','dth_prior',0.01,'dth1_prior',0.01,'fc',[1/112 1/100 1/20 1/17; 1/170 1/150 1/20 1/17],'Tdisp',logspace(log10(0.95*17),log10(1.02*170),12),'project_tag','line2p10','spec_K',6,'spec_Kt',4,'update_ref','lin_burnin','pt_restart','refT1_TNjitter','pt_burn2',375,'pt_restart_noise',true);"
for t in line2g10 line2p10; do
  [ -f ${t}_done ] && continue
  [ $t = line2g10 ] && P=$PG || P=$PP
  [ -f setup_$t.mat ] || env ENSEMBLES="[]" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_$t.setup.log 2>&1 || { echo "$t setup failed"; exit 1; }
  for c in $(seq 1 10); do
    [ -f run_$t.$c.log ] && cp run_$t.$c.log run_$t.$c.$(date +%H%M).log
    env ENSEMBLES="$c" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_$t.$c.log 2>&1 &
  done
  wait
  nice -n 5 octave --no-gui -q --eval "$P D4_step2_plot_results" > run_$t.plot.log 2>&1
  touch ${t}_done
done
