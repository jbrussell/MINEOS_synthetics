Project line2g_x03
  run tag _line2g_x03, sampler pt, archived 2026-12-03 20:17 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_line/'
  nbranch_data         = 4
  nm                   = 4
  sampler              = 'pt'
  nens                 = 4
  K                    = 6
  Tmax                 = 20
  pt_nit               = 1500
  pt_burn              = 750
  nchains              = 4
  nit                  = 3000
  burn                 = 1500
  noise_model          = 'ar1'
  noise_levels         = 'pre'
  windows              = 'auto'
  nuisance             = 'marginal'
  spec_K               = 4
  spec_Ka              = 2
  spec_Kt              = 3
  update_ref           = 'burnin'
  lin_updates          = 3
  smooth_sig           = [0.0002 0.0002]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_line2_x03.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03');          % the exact options of this run
  >> opt = load_project('line2g_x03', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script (queue_line2g_x03.sh) only. ---
As line2g (exact 2g options, no step-2 dispersion sets) but the step-2 reference is the Love + Rayleigh
ambient-noise step-1 model step1_s1AN_x03 (results/step1_ant_rayleigh: xi 1.058 at 10 km, Vsv 4.659), D2 rerun
(prep_line2_x03.mat). The container restarted at ~iteration 200 of burn-in; resumed from the checkpoints.
- start: log L of the reference -33184 (line2g: -77108); true - reference rms phase velocity Love [0.091 0.057 0.032
  0.022] (line2g [0.098 0.071 0.032 0.019]), Rayleigh [0.005 0.024 0.030 0.026] ([0.005 0.031 0.040 0.036]) km/s
- reference update at the end of burn-in ACCEPTED in all 4 ensembles (dL +35, +1049, +697, +505)
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001 / 1.001):
                 vsv   vsh   xi    R-hat xi   xi 7-60 km            60-160               160-250              250-350
  line2g         65 %  53 %  74 %  1.91       1.068 [1.054-1.081]   1.057 [1.047-1.068]  1.028 [1.005-1.047]  1.005
  line2g_ant2    84 %  69 %  75 %  1.58       1.039 [0.991-1.090]   1.064 [1.043-1.084]  1.040 [1.018-1.058]  1.008
  line2g_x03     81 %  73 %  93 %  3.48       1.072 [1.064-1.083]   1.053 [1.021-1.087]  1.022 [0.999-1.038]  1.001
  posterior median log L per ensemble minus the true model's: line2g -400..-2410 (spread 2010),
  line2g_x03 -1602..-1973 (spread 371)
Reading: the anisotropic step-1 reference gives the best recovery so far: shallow xi 1.072 (true 1.077, inside the
band), the deep false anisotropy at 160-250 km gone (1.022 [0.999-1.038], true 1.001), coverage xi 93 %, Vsh 73 %.
The ensembles end at similar log L (spread 371 vs 2010) but differ in where they put xi below 60 km (R-hat 3.5:
one ensemble puts xi ~1.11 at 60-100 km, others taper it), all ~1600-2000 log units below the true model, so they
are still not fully converged; the data cannot distinguish those xi distributions at this noise level.
