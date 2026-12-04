Project line2g_x03_fixdj
  run tag _line2g_x03_fixdj, sampler pt, archived 2026-12-04 21:00 from <scratch>/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_fixdj.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_fixdj_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_fixdj');          % the exact options of this run
  >> opt = load_project('line2g_x03_fixdj', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
line2g_x03_taudj with tau FIXED at the true delays (fix_tau true): x03 step-1 reference, the step-1 ambient-noise
dispersion sets (ant_*.mat), 10 ensembles, PT start 'refT1_TNjitter'. Run script queue_line2g_x03_fixdj.sh.
- reference update at the end of burn-in ACCEPTED: dL +254 +369 +300 -205 +643 +417 +553 +382 +478 +276 (mean +347);
  log L(true) 64510 -> 65411. Median logL per ensemble 63956-64763 (650-1450 below the truth).
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                    vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03        81 %  73 %  93 %  3.17/3.33/3.48     1.072 [1.064-1.083]   1.053 [1.021-1.087]   1.022 [0.999-1.038]
  line2g_x03d       86 %  69 %  81 %  1.58/1.40/1.52     1.059 [1.032-1.074]   1.057 [1.036-1.088]   1.033 [1.010-1.060]
  line2g_x03_taudj  77 %  44 %  43 %  1.58/1.58/1.62     1.044 [1.009-1.069]   1.055 [1.039-1.077]   1.039 [1.024-1.067]
  line2g_x03_fixdj  75 %  57 %  61 %  1.69/1.88/1.70     1.055 [1.033-1.080]   1.053 [1.039-1.070]   1.035 [1.018-1.047]
Vsv mean |err| 0.024, Vsh 0.053, xi 0.018 (taudj 0.027 / 0.065 / 0.024); chain-mean spread Vsv 0.017 (taudj 0.017).
Dispersion sets (posterior mean - true; error scale): Love 5-7 s -0.21..-0.39 % (taudj -0.18..-0.41), Rayleigh b1
5-10 s -0.24..0 %, Rayleigh b0 13-20 s -0.10..+0.02 %. Love fundamental 20-30 s ~0.4 % fast, as in taudj.
Reading: fixing tau at the truth improves Vsh/xi only modestly (coverage 57/61 % vs 44/43 %, shallow xi 1.055 vs
1.044); the same bias pattern remains (Love fundamental slow at 5-7 s and fast at 20-30 s, false anisotropy at
160-250 km). So the bias of taudj is mostly NOT the tau-structure trade-off: it is in the joint fit itself (waveforms
vs the short-period Love data, parametrization/smoothing of Vsh), with the reference start and accepted update.
