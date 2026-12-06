Project line2g_x03_taudj_sx_truestart
  run tag _line2g_x03_taudj_sx_truestart, sampler pt, archived 2026-12-06 06:05 from <work dir>

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_line/'
  nbranch_data         = 4
  nm                   = 4
  sampler              = 'pt'
  nens                 = 10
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
  smooth_sig           = [0.0002 9e-05]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_line2_x03.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sx_truestart.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sx_truestart_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sx_truestart');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sx_truestart', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

Oracle start test: line2g_x03_taudj_sx with the PT states started at the TRUE model (opt.start_true, fitted with
15 control points; T > 1 jittered around it). Priors, data, linearization and the end-of-burn-in reference update
as in line2g_x03_taudj_sx.
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                              vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03_taudj_sx         77 %  58 %  59 %  1.76/1.86/1.96     1.051 [1.028-1.070]   1.052 [1.039-1.068]   1.037 [1.023-1.056]
  line2g_x03_taudj_sx_noxp    84 %  54 %  48 %  1.93/1.96/2.01     1.047 [1.003-1.072]   1.056 [1.039-1.071]   1.040 [1.016-1.068]
  line2g_x03_taudj_sx_truestart 89 % 91 % 96 %  1.47/1.39/1.42     1.071 [1.052-1.089]   1.056 [1.046-1.068]   1.016 [0.995-1.039]
Mean |err| Vsv 0.019, Vsh 0.029, xi 0.007 (taudj_sx 0.023 / 0.055 / 0.020). sigma_xi 0.045 (as taudj_sx).
Reference update accepted (+839..+1071 for every ensemble; taudj_sx -124..+744).
Chain median logL 65060-65770 (taudj_sx 64400-65200), true model 66730 with the updated reference.
Tau: no record shifted by a whole cycle (taudj_sx 1 of 8); rms constant-tau error 1.9 / 0.8 / 1.7 / 1.8 s.
Dispersion sets (posterior mean - true): Love 5-7 s -0.26..-0.45 %, Rayleigh b1 -0.07..-0.25 %, Rayleigh b0
within 0.15 %: the short-period slow bias is present even here, so it is not a property of the mode found.
Reading: started at the truth, the chains stay there (xi coverage 96 %, the xi step at ~160 km kept, no false
anisotropy at 160-250 km) and they fit the data better (~500 log units) than the taudj_sx chains started at the
step-1 reference. The same priors and likelihood therefore favour the truth: the xi underestimate of the
reference-started runs is a sampling (burn-in / mode-finding) limit, not a prior or likelihood bias.
The chains still sit ~1000 below log L(true); with the noise parameters sampled (rather than sigma_true) this
gap is not directly a misfit.
