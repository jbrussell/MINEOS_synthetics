#!/bin/bash
# Line test 2q (work11): 2l (original band 17-112 s, data ASWMS_line/, prep_line2.mat) with spec_K 6 and spec_Kt 4,
# as 2p, from scratch: separates the effect of the larger nuisance bases from that of the wider Rayleigh band (2p).
# tau free, update_ref 'lin_burnin', pt_restart 'refT1_TNjitter' + pt_restart_noise, pt_burn2 375.
S=/tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad
cd $S/work11/RL_array_multimode_waveform_inv || exit 1
B=$(grep '^B=' $S/queue_line2ij.sh | sed 's/^B="//; s/"$//')
P="$B,'project_tag','line2q','spec_K',6,'spec_Kt',4,'update_ref','lin_burnin','pt_restart','refT1_TNjitter','pt_burn2',375,'pt_restart_noise',true);"
[ -f setup_line2q.mat ] || env ENSEMBLES="[]" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_line2q.setup.log 2>&1 || exit 1
for c in 1 2 3 4; do
  env ENSEMBLES="$c" nice -n 5 octave --no-gui -q --eval "$P D3_step2_waveform_inv" > run_line2q.$c.log 2>&1 &
done
wait
nice -n 5 octave --no-gui -q --eval "$P D4_step2_plot_results" > run_line2q.plot.log 2>&1
touch line2q_done
