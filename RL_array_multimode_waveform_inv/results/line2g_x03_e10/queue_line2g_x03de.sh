#!/bin/bash
# Two runs from the x03 step-1 model (prep_line2_x03.mat, made for line2g_x03), exact 2g options otherwise:
#   line2g_x03d   : + the step-1 ambient-noise dispersion data as step-2 dispersion sets (own MINEOS kernels, own
#                   sampled error scales): Love branch 0 5-7 s (11), Rayleigh branch 1 5-10 s (11), Rayleigh branch 0
#                   13-20 s (8); the very data of step 1 (ant_*.mat written from step1_s1AN_x03.mat). 4 ensembles.
#   line2g_x03_e10: line2g_x03 with 10 ensembles (4 at a time on 4 cores: all burn-ins first, then sampling).
# Resumes from checkpoints when rerun.
cd <work dir> || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
B="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','noise',0.005,'ckpt_every',25,'aswms_dir','ASWMS_line/','prepfile','prep_line2_x03.mat','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','fix_tau',true,'dth_prior',0.01,'dth1_prior',0.01,'update_ref','burnin'"
PD="$B,'nens',4,'project_tag','line2g_x03d'); opt.s2_disp_sets = struct('name',{'love_ant_b0','rayleigh_ant_b1','rayleigh_ant_b0'},'wave',{'love','rayleigh','rayleigh'},'branch',{0,1,0},'file',{'ant_love_b0.mat','ant_rayleigh_b1.mat','ant_rayleigh_b0.mat'},'range',{[0.1 10],[0.1 10],[0.1 10]});"
PE="$B,'nens',10,'project_tag','line2g_x03_e10');"
oct() { nice -n 5 octave --no-gui -q --eval "$1" > "$2" 2>&1; }
# line2g_x03d
t=line2g_x03d
if [ ! -f ${t}_done ]; then
  [ -f setup_$t.mat ] || ENSEMBLES="[]" oct "$PD D3_step2_waveform_inv" run_$t.setup.log || { echo "$t setup failed"; exit 1; }
  for c in 1 2 3 4; do
    [ -f run_$t.$c.log ] && cp run_$t.$c.log run_$t.$c.$(date +%H%M).log
    ENSEMBLES="$c" oct "$PD D3_step2_waveform_inv" run_$t.$c.log &
  done
  wait
  oct "$PD D4_step2_plot_results" run_$t.plot.log; touch ${t}_done
fi
# line2g_x03_e10
t=line2g_x03_e10
if [ ! -f ${t}_done ]; then
  [ -f setup_$t.mat ] || ENSEMBLES="[]" oct "$PE D3_step2_waveform_inv" run_$t.setup.log || { echo "$t setup failed"; exit 1; }
  export PE; export -f oct
  # pass 1: all 10 burn-ins, 4 at a time (BURN_ONLY exits after the burn-in; the reference update
  # needs every ensemble's burn-in, so a single pass with -P 4 deadlocks); pass 2: update + sampling
  seq 1 10 | xargs -P 4 -I{} bash -c '[ -f chain_line2g_x03_e10_$(printf %02d {})_burn.mat ] || BURN_ONLY=1 ENSEMBLES="{}" oct "$PE D3_step2_waveform_inv" run_line2g_x03_e10.{}.burn.log'
  seq 1 10 | xargs -P 4 -I{} bash -c '[ -f run_line2g_x03_e10.{}.log ] && cp run_line2g_x03_e10.{}.log run_line2g_x03_e10.{}.$(date +%H%M).log; ENSEMBLES="{}" oct "$PE D3_step2_waveform_inv" run_line2g_x03_e10.{}.log'
  oct "$PE D4_step2_plot_results" run_$t.plot.log; touch ${t}_done
fi
touch <scratch>/x03de_done
