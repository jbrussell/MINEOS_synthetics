Project line2g_x03_taudj_sx
  run tag _line2g_x03_taudj_sx, sampler pt, archived 2026-12-04 22:45 from <scratch>/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sx.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sx_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sx');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sx', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
line2g_x03_taudj (tau sampled, x03 step-1 reference, ambient-noise dispersion sets, 10 ensembles, PT start
'refT1_TNjitter') with the smoothness prior on [Vsv, xi] instead of [Vsv, Vsh]: smooth_param 'vsv_xi', smooth_sig
[2e-4 km/s/km^2, 9e-5 1/km^2] (comparable to [2e-4 2e-4] on [Vsv, Vsh] via dVsh/dxi ~ Vsv/2). Run script
queue_line2g_x03_taudj_sx.sh (started after line2g_x03_fixdj).
- reference update at the end of burn-in ACCEPTED: dL +446 +595 +6 +544 +685 -124 -84 +744 +361 +688 (mean +386);
  log L(true) 64110 -> 66417. Median logL per ensemble 64404-65203 (1200-2000 below the truth).
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                       vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03           81 %  73 %  93 %  3.17/3.33/3.48     1.072 [1.064-1.083]   1.053 [1.021-1.087]   1.022 [0.999-1.038]
  line2g_x03_taudj     77 %  44 %  43 %  1.58/1.58/1.62     1.044 [1.009-1.069]   1.055 [1.039-1.077]   1.039 [1.024-1.067]
  line2g_x03_fixdj     75 %  57 %  61 %  1.69/1.88/1.70     1.055 [1.033-1.080]   1.053 [1.039-1.070]   1.035 [1.018-1.047]
  line2g_x03_taudj_sx  77 %  58 %  59 %  1.76/1.86/1.96     1.051 [1.028-1.070]   1.052 [1.039-1.068]   1.037 [1.023-1.056]
Vsv mean |err| 0.023, Vsh 0.055, xi 0.020 (taudj 0.027 / 0.065 / 0.024); chain-mean spread Vsv 0.019.
Dispersion sets (posterior mean - true; error scale): Love 5-7 s 0..-0.06 % (taudj -0.18..-0.41 %, 1.41),
Rayleigh b1 5-10 s -0.09..+0.04 % (1.30), Rayleigh b0 13-20 s -0.01..+0.06 % (1.55): all three sets now fit at the
truth. Love fundamental 20-30 s still ~0.4 % fast. Tau: 1 of 8 records shifted by a whole cycle (taudj 2); rms
constant-tau error 5.3 / 1.9 / 1.3 / 2.6 s by branch (taudj 13.6 / 2.1 / 0.5 / 2.5).
Reading: smoothing [Vsv, xi] removes the short-period Love misfit of taudj (the [Vsv, Vsh] prior made a sharp
shallow Vsh change costly; Vsh now follows Vsv near the seafloor) and gains about as much Vsh/xi coverage as fixing
tau (58/59 % vs fixdj 57/61 %), with tau sampled. The remaining xi error is the shape: the posterior xi is a smooth
gradient from ~1.07 at 10 km to ~1.0 at 330 km, while the true xi is ~1.08 to 60 km and steps to 1.0 at ~160 km;
the curvature prior turns the step into a ramp (too low above 160 km, false anisotropy 160-250 km).
