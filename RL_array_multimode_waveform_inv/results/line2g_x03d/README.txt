Project line2g_x03d
  run tag _line2g_x03d, sampler pt, archived 2026-12-03 22:34 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03d.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03d_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03d');          % the exact options of this run
  >> opt = load_project('line2g_x03d', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run scripts only. ---
As line2g_x03 (step-2 reference = the x03 step-1 model, tau fixed at the truth, 4 ensembles) plus the step-1
ambient-noise dispersion data as step-2 dispersion sets (own MINEOS kernels and error scales; the very data of
step 1, files ant_*.mat written from step1_s1AN_x03.mat): Love b0 5-7 s (11), Rayleigh b1 5-10 s (11), Rayleigh b0
13-20 s (8). Run script queue_line2g_x03de.sh (with line2g_x03_e10); the container restarted once (resumed).
- reference update at the end of burn-in REJECTED (dL -50, -476, -705, -1517): reference kept (line2g_x03: accepted)
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                 vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g         65 %  53 %  74 %  1.63/1.34/1.91     1.068 [1.054-1.081]   1.057 [1.047-1.068]   1.028 [1.005-1.047]
  line2g_x03     81 %  73 %  93 %  3.17/3.33/3.48     1.072 [1.064-1.083]   1.053 [1.021-1.087]   1.022 [0.999-1.038]
  line2g_x03d    86 %  69 %  81 %  1.58/1.40/1.52     1.059 [1.032-1.074]   1.057 [1.036-1.088]   1.033 [1.010-1.060]
Dispersion sets, posterior mean - truth (error scale median): Love 5-7 s -0.59..-0.84 % (2.00), Rayleigh b1 5-10 s
-0.61..-0.04 % (1.41), Rayleigh b0 13-20 s -0.28..0 % (1.64).
Reading: the dispersion data make the ensembles agree better (R-hat ~1.5 vs ~3.3, chain-mean spread of Vsv 0.024 vs
0.034) and improve Vsv (mean |err| 0.018 vs 0.030 km/s) but not xi: the waveforms still pull the shallow Vsh slow
(Love 5-7 s 0.6-0.8 % slow, error scale 2), shallow xi 1.059 (x03: 1.072) and some false anisotropy at 160-250 km
again. Without the accepted reference update the noise scale stays higher (sigma/sigma_true 3.0-3.5 vs 2.3-3.1).
