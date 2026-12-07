Project line2g_x03_taudj_sx_jb2_rs_wc_lb
  run tag _line2g_x03_taudj_sx_jb2_rs_wc_lb, sampler pt, archived 2026-12-07 21:20 from <scratch>/work11/RL_array_multimode_waveform_inv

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
  update_ref           = 'lin_burnin'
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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sx_jb2_rs_wc_lb.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sx_jb2_rs_wc_lb_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sx_jb2_rs_wc_lb');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sx_jb2_rs_wc_lb', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
line2g_x03_taudj_sx_jb2_rs_wc (jb2 + restart + joint-move width cap, 4 ensembles) with update_ref 'lin_burnin',
lin_updates 3: the 750-iteration burn-in in 3 stages of 250, a MINEOS linearization update after stages 1 and 2, and
the full reference update (MINEOS + idagrn6) after stage 3, then the restart with a 375-iteration second burn-in.
The joint move carries across the stages and keeps learning (Hessian at it 150 of each stage). Run script
queue_line_lb_fc_b16.sh (first of three runs).
- both linearization updates done; full update accepted (log L(true) 64,110 -> 66,177; end-of-burn-in states +664
  to +697); restart in all 4 ensembles.

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                                 vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03_taudj_sx_jb2 (10)    75 %  54 %  64 %  2.10/2.06/2.30     1.068 [1.053-1.078]   1.052 [1.043-1.061]   1.026 [1.007-1.052]
  line2g_x03_taudj_sx_jb2_rs_wc   66 %  32 %  79 %  1.62/1.42/1.70     1.070 [1.064-1.076]   1.055 [1.041-1.065]   1.017 [0.994-1.032]
  line2g_x03_taudj_sx_jb2_rs_wc_lb 67 % 44 %  73 %  1.47/1.28/1.36     1.069 [1.064-1.075]   1.056 [1.048-1.065]   1.018 [1.007-1.030]
Mean |err| Vsv 0.023, Vsh 0.032, xi 0.009 (rs_wc 0.025 / 0.035 / 0.008).
Per ensemble (ridge_check_line2g_x03/ridge_check3.txt): xi -0.007 / +0.017, mean |band error| 0.010; Vsv -0.018 /
+0.006, 0.010; gap 829-1,265 (rs_wc: xi -0.007 / +0.016, 0.011; Vsv -0.017 / +0.010, 0.012; gap 1,021-1,442).
Joint move at T = 1: cov 13-24 %, hess 17-23 %.
Reading: same place on the xi trade-off as rs_wc, but the ensembles agree better (R-hat xi 1.36 vs 1.70, Vsv 1.47 vs
1.62, Vsh 1.28 vs 1.42; chain-mean spread Vsv 0.008 vs 0.015), they fit better (gap 829-1,265 vs 1,021-1,442), and
Vsh coverage is up (44 vs 32 %); the posteriors are a little narrower (Vsv 5-95 width 0.036 vs 0.053).
