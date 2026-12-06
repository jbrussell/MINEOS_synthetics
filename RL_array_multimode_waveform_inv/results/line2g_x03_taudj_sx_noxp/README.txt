Project line2g_x03_taudj_sx_noxp
  run tag _line2g_x03_taudj_sx_noxp, sampler pt, archived 2026-12-06 04:13 from <work dir>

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
  xi_ref_hier          = false
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_line2_x03.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sx_noxp.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sx_noxp_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sx_noxp');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sx_noxp', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
Same as line2g_x03_taudj_sx (smooth [Vsv, xi] = [2e-4 9e-5]) but with the xi-toward-1 prior off
(xi_ref_hier false, xi_ref_sig 0): xi is limited only by the uniform 0.85-1.15 bound and the curvature prior.
                            vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03_taudj_sx       77 %  58 %  59 %  1.76/1.86/1.96     1.051 [1.028-1.070]   1.052 [1.039-1.068]   1.037 [1.023-1.056]
  line2g_x03_taudj_sxstrong 79 %  47 %  53 %  1.84/2.77/2.61     1.057 [1.019-1.076]   1.051 [1.036-1.065]   1.035 [1.017-1.066]
  line2g_x03_taudj_sxweak   82 %  52 %  53 %  1.68/1.39/1.32     1.046 [1.019-1.064]   1.054 [1.039-1.068]   1.039 [1.025-1.060]
  line2g_x03_taudj_sx_noxp  84 %  54 %  48 %  1.93/1.96/2.01     1.047 [1.003-1.072]   1.056 [1.039-1.071]   1.040 [1.016-1.068]
Mean |err| Vsv 0.024, Vsh 0.059, xi 0.023. Reference update accepted (-103..+632).
Dispersion sets (posterior mean - true): Love 5-7 s -0.22..-0.39 %; Rayleigh b1 5-10 s -0.04..-0.33 %;
Rayleigh b0 13-20 s within 0.15 %. Tau: 1 of 8 records shifted by a whole cycle. Chain median logL
64300-64890 vs 66144 at the true model.
Reading: removing the xi-toward-1 prior does not raise the shallow xi (1.047 vs 1.051 with it) and does not
remove the false anisotropy at 160-250 km. The underestimate of lithospheric xi is not caused by that prior;
together with the smoothing tests it points to the sampler not reaching the true-model region (all chains
1250-1840 log units below the truth).
