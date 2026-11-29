#!/bin/bash
# NoMelt geometry (default stations_nomelt.txt, 16 stations; events_nomelt_2012.cmt, 15 events) with the 2l and 2p
# setups, arrival-angle priors at their defaults (dth_prior 5, dth1_prior 5 deg; the line tests held them at 0.01).
# nomelt2l: band 17-112 s for both wave types.
# Both runs: spec_K 6, spec_Kt 5 (B on 6 hats, tau to the quartic term). With 2l's 4 / 3 the true structure fits the
# long (7600-9500 km) Rayleigh paths with chi^2 up to 4000 (log L(true) -1.9e7); with 6 / 4 still 1.5-4.9; 6 / 5: 0.83-1.6.
# nomelt2p: Love 17-112 s, Rayleigh 17-170 s (full weight 20-150 s), 12 dispersion nodes 16-173 s.
# Both: noise 0.005 of the peak, tau free, update_ref 'lin_burnin', pt_restart 'refT1_TNjitter' + pt_restart_noise, pt_burn2 375.
S=/tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad
cd $S/work11/RL_array_multimode_waveform_inv || exit 1
H="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('noise',0.005,'ckpt_every',25"
BL="$H,'aswms_dir','ASWMS_nomelt/','prepfile','prep_nomelt2l.mat'"
BP="$H,'aswms_dir','ASWMS_nomelt150/','prepfile','prep_nomelt2p.mat','fc',[1/112 1/100 1/20 1/17; 1/170 1/150 1/20 1/17],'Tdisp',logspace(log10(0.95*17),log10(1.02*170),12)"
# Events left out: Rayleigh radiation toward NoMelt near a node (R0 amplitude / max over azimuth 0.11-0.28, from
# work10 radpat_run/radpat_rank, true model, 17-112 s): 201210091232A, 201204210116A, 201203140908A (also Love-nodal, 0.13).
# (201207282004A is already dropped by A2.) The two other poorly fitting long-path Rayleigh events (201203252237A,
# 201208311247A; R0 ratio 0.85-0.86) are not nodal and are kept.
X="'exclude_events',{{'201210091232A','201204210116A','201203140908A'}},'update_ref','lin_burnin','pt_restart','refT1_TNjitter','pt_burn2',375,'pt_restart_noise',true);"
PL="$BL,'project_tag','nomelt2l','spec_K',6,'spec_Kt',5,$X"
PP="$BP,'project_tag','nomelt2p','spec_K',6,'spec_Kt',5,$X"
oct() { nice -n 5 octave --no-gui -q --eval "$1" > "$2" 2>&1; }
# data (A0-A3) and prep (D2) for both, two at a time
for v in L P; do
  eval B=\$B$v; eval PR=\$P$v; d=$(echo "$B" | sed -n "s/.*'aswms_dir','\([^']*\)'.*/\1/p"); t=nomelt2$(echo $v | tr LP lp)
  ( if [ ! -f ${d}winpara_done ]; then
      oct "$B); A0_synth_make_sac_data; A1_sac2eventmat; A2_cleanup_events; A3_run_autowinpick" run_$t.data.log || { echo "$t data failed"; exit 1; }
      touch ${d}winpara_done
    fi
    [ -f prep_$t.mat ] || oct "$PR D2_step2_prep_mineos_idagrn" run_$t.prep.log || { echo "$t prep failed"; exit 1; } ) &
done
wait
# nomelt2p setup alongside nomelt2l (check its log L(true) before its ensembles start)
[ -f setup_nomelt2p.mat ] || env ENSEMBLES="[]" nice -n 5 octave --no-gui -q --eval "$PP D3_step2_waveform_inv" > run_nomelt2p.setup.log 2>&1 &
for t in nomelt2l nomelt2p; do
  [ -f ${t}_done ] && continue
  [ $t = nomelt2l ] && P=$PL || P=$PP
  [ -f setup_$t.mat ] || env ENSEMBLES="[]" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_$t.setup.log 2>&1 || { echo "$t setup failed"; continue; }
  for c in 1 2 3 4; do
    env ENSEMBLES="$c" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_$t.$c.log 2>&1 &
  done
  wait
  oct "$P D4_step2_plot_results" run_$t.plot.log
  touch ${t}_done
done
