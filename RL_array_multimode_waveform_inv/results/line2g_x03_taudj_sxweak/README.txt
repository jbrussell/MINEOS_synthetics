Project line2g_x03_taudj_sxweak
  run tag _line2g_x03_taudj_sxweak, sampler pt, archived 2026-12-06 02:36 from <work dir>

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
  smooth_sig           = [0.0002 0.00018]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_line2_x03.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sxweak.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sxweak_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sxweak');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sxweak', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
xi smoothing sigma (vsv_xi, per 10 km): sxstrong 4.5e-5, taudj_sx 9e-5, sxweak 1.8e-4 (2x weaker); Vsv 2e-4 in all.
                            vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03_taudj          77 %  44 %  43 %  1.58/1.58/1.62     1.044 [1.009-1.069]   1.055 [1.039-1.077]   1.039 [1.024-1.067]
  line2g_x03_taudj_sxstrong 79 %  47 %  53 %  1.84/2.77/2.61     1.057 [1.019-1.076]   1.051 [1.036-1.065]   1.035 [1.017-1.066]
  line2g_x03_taudj_sx       77 %  58 %  59 %  1.76/1.86/1.96     1.051 [1.028-1.070]   1.052 [1.039-1.068]   1.037 [1.023-1.056]
  line2g_x03_taudj_sxweak   82 %  52 %  53 %  1.68/1.39/1.32     1.046 [1.019-1.064]   1.054 [1.039-1.068]   1.039 [1.025-1.060]
Mean |err| Vsv 0.026, Vsh 0.060, xi 0.022. Reference update accepted (-50..+715).
Dispersion sets (posterior mean - true): Love 5-7 s -0.15..-0.37 % (sx 0..-0.06 %, sxstrong -0.20..-0.35 %);
Rayleigh b1 within 0.05 %; Rayleigh b0 within 0.09 %. Tau: 1 of 8 records shifted by a whole cycle.
Chain median logL 63600-64760 vs 66036 at the true model.
Reading: xi smoothing strength over a factor 4 hardly moves the xi band means (all ~1.05 / 1.05 / 1.04): the ramp
shape and the deficit near the seafloor are not set by the xi curvature prior. The good Love 5-7 s fit of taudj_sx
is not reproduced at either side, so it looks like the mode those ensembles found rather than an effect of the
smoothing value. All chains stay 1300-2400 log units below the truth: a sampling limit.
