#!/bin/bash
# Line test 2p (work11): 2l with the Rayleigh band extended to 150 s. Love band unchanged (17-112 s, full 20-100 s),
# Rayleigh 17-170 s (full 20-150 s): new synthetic data, windows (A0-A3, ASWMS_line150/) and prep (D2, 12 dispersion
# nodes 16-173 s). Then as 2l: tau free, update_ref 'lin_burnin', pt_restart 'refT1_TNjitter' + pt_restart_noise, pt_burn2 375.
# B on 6 hat functions and tau on 4 Legendre terms: with the default 4 and 3 over the wider band (17-170 s) the
# true structure fits with chi^2 14.5 (Love) and 481 (Rayleigh); with 6 and 4, 1.08 and 1.52 (2l band, 4 and 3: 1.13, 1.47).
S=/tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad
cd $S/work11/RL_array_multimode_waveform_inv || exit 1
B="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','aswms_dir','ASWMS_line150/','noise',0.005,'ckpt_every',25,'prepfile','prep_line2p.mat','dth_prior',0.01,'dth1_prior',0.01,'fc',[1/112 1/100 1/20 1/17; 1/170 1/150 1/20 1/17],'Tdisp',logspace(log10(0.95*17),log10(1.02*170),12)"
P="$B,'project_tag','line2p','spec_K',6,'spec_Kt',4,'update_ref','lin_burnin','pt_restart','refT1_TNjitter','pt_burn2',375,'pt_restart_noise',true);"
oct() { nice -n 5 octave --no-gui -q --eval "$1" > "$2" 2>&1; }
if [ ! -f ASWMS_line150/winpara_done ]; then
  oct "$B); A0_synth_make_sac_data; A1_sac2eventmat; A2_cleanup_events; A3_run_autowinpick" run_line2p.data.log || { echo "data failed"; exit 1; }
  touch ASWMS_line150/winpara_done
fi
[ -f prep_line2p.mat ] || oct "$P D2_step2_prep_mineos_idagrn" run_line2p.prep.log || { echo "prep failed"; exit 1; }
[ -f setup_line2p.mat ] || env ENSEMBLES="[]" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_line2p.setup.log 2>&1 || { echo "setup failed"; exit 1; }
for c in 1 2 3 4; do
  env ENSEMBLES="$c" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_line2p.$c.log 2>&1 &
done
wait
oct "$P D4_step2_plot_results" run_line2p.plot.log
touch line2p_done
