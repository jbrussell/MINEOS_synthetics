Project line2g_x03_taudj_sx_jb2_rs_wc
  run tag _line2g_x03_taudj_sx_jb2_rs_wc, sampler pt, archived 2026-12-07 16:43 from <scratch>/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sx_jb2_rs_wc.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sx_jb2_rs_wc_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sx_jb2_rs_wc');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sx_jb2_rs_wc', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
line2g_x03_taudj_sx_jb2 (x03 step 1 with Rayleigh + Love + ambient noise, ambient-noise dispersion in step 2,
joint Vsv + xi move 'both', nT 3) with 4 ensembles, plus pt_restart 'refT1_TNjitter' (restart around the updated
reference, second burn-in 375 iterations in which the joint move keeps learning, pt_restart_joint 'carry') and the
joint-move width cap joint_wcap 0.1 (commit 0ea500b). (The uncapped version, line2g_x03_taudj_sx_jb2_rs, was
stopped before it finished.)

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                                vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03_taudj_sx_jb2 (10)   75 %  54 %  64 %  2.10/2.06/2.30     1.068 [1.053-1.078]   1.052 [1.043-1.061]   1.026 [1.007-1.052]
  line2g_s1R_taudj_sx_jb2_rs     70 %  35 %  70 %  1.51/1.26/1.18     1.068 [1.062-1.073]   1.050 [1.042-1.066]   1.024 [0.998-1.040]
  line2g_x03_taudj_sx_jb2_rs_wc  66 %  32 %  79 %  1.62/1.42/1.70     1.070 [1.064-1.076]   1.055 [1.041-1.065]   1.017 [0.994-1.032]
Mean |err| Vsv 0.025, Vsh 0.035, xi 0.008 (jb2 0.028 / 0.040 / 0.012; s1R restart 0.023 / 0.039 / 0.012).
- reference update accepted: log L(true) 64,110 -> 66,310 (jb2 with 10 ensembles -> 65,684);
- per ensemble (ridge_check3.txt): xi shallow -0.007 / deep +0.016, mean |band error| 0.011; Vsv -0.017 / +0.010,
  0.012; gap 1,021-1,442. jb2's first 4 ensembles: xi -0.006 / +0.016, 0.011; Vsv -0.016 / +0.004, 0.009;
  gap 669-888;
- joint move at T = 1 (second burn-in + sampling): cov 10-17 %, hess 16-20 %; hess step 14-24, cov 0.44-1.27;
- width cap: 0-2 of 6-10 Hessian directions capped per Hessian, mostly the early ones (it 150, 300 of either
  burn-in); widest Laplace width 8.8 scaled units (uncapped runs: up to 234 at second-burn-in it 150). This
  run's second-burn-in it-150 Hessian had no near-null directions (all eigenvalues >= 300; joint_move_learning/
  joint_hsnap_line2g_x03_taudj_sx_jb2_rs_wc_01.png).
Reading: against jb2's own first 4 ensembles the xi recovery is the same (shallow/deep -0.007/+0.016 vs
-0.006/+0.016); the restart improves the agreement between ensembles (R-hat xi 1.70, Vsv 1.62, Vsh 1.42; jb2's 10
ensembles 2.30/2.10/2.06, not strictly comparable with 4) but less than for the Rayleigh-only run (xi 1.18), and the
fit gap is larger than jb2's first 4. Vsv deep error +0.010 vs +0.004.
