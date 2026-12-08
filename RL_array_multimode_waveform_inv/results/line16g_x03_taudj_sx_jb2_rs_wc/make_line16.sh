# 16-branch "true" waveforms for the line test: A0-A3 into ASWMS_line16/ (nbranch_data 16; otherwise as ASWMS_line/:
# same stations, event, noise 0.005, seed), then the step-2 prep with the x03 step-1 reference (prep_line16_x03.mat).
cd /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
B="addpath('../run_MINEOS/shims'); graphics_toolkit('gnuplot'); opt = struct('stationfile','stations_line_201210280304A_2000km.txt','eventfile','events_201210280304A.cmt','aswms_dir','ASWMS_line16/','noise',0.005,'nbranch_data',16,'prepfile','prep_line16_x03.mat','s1_file','step1_s1AN_x03.mat','s1_final','RLinv_step1_s1AN_x03','refid','RLinv_step1_s1AN_x03','project_tag','line16_data');"
oct() { nice -n 19 octave --no-gui -q --eval "$1" > "$2" 2>&1; }
if [ ! -f ASWMS_line16/winpara_done ]; then
  oct "$B A0_synth_make_sac_data; A1_sac2eventmat; A2_cleanup_events; A3_run_autowinpick" run_line16.data.log || { echo "data failed"; exit 1; }
  touch ASWMS_line16/winpara_done
fi
[ -f prep_line16_x03.mat ] || oct "$B D2_step2_prep_mineos_idagrn" run_line16.prep.log || { echo "prep failed"; exit 1; }
touch line16_data_done
