Project line2g_s1R_taudj_sx_jb2_rs
  run tag _line2g_s1R_taudj_sx_jb2_rs, sampler pt, archived 2026-12-07 15:31 from <scratch>/work11/RL_array_multimode_waveform_inv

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
  prepfile             = 'prep_line2.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_s1R_taudj_sx_jb2_rs.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_s1R_taudj_sx_jb2_rs_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_s1R_taudj_sx_jb2_rs');          % the exact options of this run
  >> opt = load_project('line2g_s1R_taudj_sx_jb2_rs', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
line2g_s1R_taudj_sx_jb2 (Rayleigh-only 20-150 s isotropic step 1, no step-2 dispersion, joint move, 4 ensembles)
plus pt_restart 'refT1_TNjitter': after the accepted reference update the PT states restart around it, with a
second burn-in of 375 iterations in which the joint move keeps learning (pt_restart_joint 'carry', commit
9a79a04), then 750 sampling iterations. The first burn-in is identical to line2g_s1R_taudj_sx_jb2 (same seeds,
same reference update 61,679 -> 65,755), so the restart is the only difference.

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                              vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_s1R_taudj_sx_jb2      64 %  44 %  73 %  2.79/2.16/2.07     1.066 [1.062-1.070]   1.057 [1.048-1.075]   1.019 [0.992-1.038]
  line2g_s1R_taudj_sx_jb2_rs   70 %  35 %  70 %  1.51/1.26/1.18     1.068 [1.062-1.073]   1.050 [1.042-1.066]   1.024 [0.998-1.040]
Mean |err| Vsv 0.023, Vsh 0.039, xi 0.012 (without the restart 0.032 / 0.039 / 0.011).
- ensembles agree far better: R-hat median xi 1.18 (2.07), Vsv 1.51 (2.79), Vsh 1.26 (2.16); chain-mean spread
  xi 0.006 (0.014), Vsv 0.016 (0.027);
- per ensemble (ridge_check3.txt): xi shallow -0.009 / deep +0.023, mean |band error| 0.015 (without 0.014);
  Vsv -0.017 / +0.003 km/s, mean |band error| 0.011 (0.017): the deep Vsv bias is gone;
- gap to the true log L 1,183-1,349 (without 729-1,265): a narrower range, slightly lower median fit;
- joint move at T = 1 (second burn-in + sampling): cov 10-12 %, hess 14-22 %; hess step 9.7-23. The Hessian
  at second-burn-in it 150 was taken far from the maximum and gave out-of-bounds directions until it 300
  (results/joint_move_learning).
Reading: the restart does not move the ensembles further along the xi trade-off (they were already near jb2's
place) but makes them agree with each other and removes the Vsv bias.
