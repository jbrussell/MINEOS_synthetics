Project line2g_x03_taudj_sx_blk
  run tag _line2g_x03_taudj_sx_blk, sampler pt, archived 2026-12-06 16:30 from <work dir>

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sx_blk.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sx_blk_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sx_blk');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sx_blk', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

Block-move test: line2g_x03_taudj_sx plus 'p_block' 0.3 (30 % of the structural moves change all Vsv or
xi values together along a random depth pattern, lr_common 'propose' move 5: tilt / shallow block / deep
block about a random pivot depth, step = step_vs / step_xi). Everything else as line2g_x03_taudj_sx
(ordinary start at the step-1 reference, 10 ensembles, reference update at the end of burn-in).
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                              vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03_taudj_sx         77 %  58 %  59 %  1.76/1.86/1.96     1.051 [1.028-1.070]   1.052 [1.039-1.068]   1.037 [1.023-1.056]
  line2g_x03_taudj_sx_truestart 89 % 91 % 96 %  1.47/1.39/1.42     1.071 [1.052-1.089]   1.056 [1.046-1.068]   1.016 [0.995-1.039]
  line2g_x03_taudj_sx_blk     73 %  47 %  45 %  1.82/2.23/2.54     1.053 [1.040-1.065]   1.053 [1.040-1.065]   1.040 [1.025-1.052]
Mean |err| Vsv 0.021, Vsh 0.052, xi 0.022 (taudj_sx 0.023 / 0.055 / 0.020). xi 5-95 % width 0.033 (taudj_sx 0.050).
Block-move acceptance (burn-in, T = 1): Vsv 8-21 %, xi 22-38 % (one-point value moves: Vsv 11-35 %, xi 18-31 %).
Reference update accepted (+15..+767 per ensemble). Chain median log L 64353-64721 (taudj_sx 64404-65203).
Ridge check (results/ridge_check_line2g_x03, ridge_check_blk.png): the blk ensembles sit at the same place on the
shallow/deep xi ridge as taudj_sx (mean shallow error -0.024 vs -0.026, deep +0.039 vs +0.036, mean |error|
0.024 vs 0.025; corr(shallow, deep) -0.81); none reaches the truth end.
Reading: the block moves are accepted often but do not move the chains along the ridge toward the truth, and
the posterior is narrower with a worse R-hat (each ensemble settles more tightly in its own place). So the
barrier between the reference-started chains and the truth is not crossed by moving xi values together along
the ridge either; it is likely coupled to other parameters (Vsv/Vsh and the path nuisance tau, B move with
xi). Block moves are not recommended (p_block stays 0 by default).
