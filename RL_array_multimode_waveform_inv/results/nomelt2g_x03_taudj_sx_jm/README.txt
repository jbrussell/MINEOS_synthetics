Project nomelt2g_x03_taudj_sx_jm
  run tag _nomelt2g_x03_taudj_sx_jm, sampler pt, archived 2026-12-07 07:28 from <scratch>/work11/RL_array_multimode_waveform_inv

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_nomelt/'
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
  spec_K               = 6
  spec_Ka              = 2
  spec_Kt              = 5
  update_ref           = 'burnin'
  lin_updates          = 3
  smooth_sig           = [0.0002 9e-05]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_nomelt2_x03.mat'
  exclude_events       = {'201210091232A', '201204210116A', '201203140908A'}

Synthetic data (A0, ASWMS_nomelt/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_nomelt2g_x03_taudj_sx_jm.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_nomelt2g_x03_taudj_sx_jm_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('nomelt2g_x03_taudj_sx_jm');          % the exact options of this run
  >> opt = load_project('nomelt2g_x03_taudj_sx_jm', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
nomelt2g_x03_taudj_sx plus the learned joint Vsv + xi move ('p_joint' 0.4; joint_move.m, joint_mode 'cov',
joint_nT 1, other joint_* defaults): 40 % of the structural moves shift the Vsv and xi control values together
along one of the 4 leading eigenvectors of the covariance of the last 300 T = 1 states (35 depths, Moho to
zmax, scaled by step_vs / step_xi), learned and step-adapted (target 30 % acceptance) in the burn-in only,
then frozen. No tau-cycle check, no block moves. Everything else as nomelt2g_x03_taudj_sx. Run script
queue_nomelt2g_x03_taudj_sx_jm.sh.
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                              vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  nomelt2g_x03_taudj_sx        82 %  69 %  59 %  1.51/1.72/1.73     1.029 [0.987-1.074]   1.051 [1.032-1.077]   1.060 [1.026-1.101]
  nomelt2g_x03_taudj_sx_jm     77 %  68 %  64 %  1.86/1.98/1.96     1.050 [1.014-1.093]   1.049 [1.027-1.066]   1.046 [1.018-1.081]
Mean |err| Vsv 0.027, Vsh 0.065, xi 0.024 (without the move 0.030 / 0.083 / 0.034).
- joint move: T = 1 acceptance 21-33 % in the burn-in, 21-53 % in the sampling phase (512-571 tries per
  ensemble); learned steps 0.14-1.43 (a factor 10 between ensembles);
- chain median log L 281,832-283,015 (gap to the truth 4,595-5,778; without: 280,899-282,514,
  5,096-6,711): every ensemble's median above 281,800, the lowest ones gained most;
- reference update at the end of burn-in ACCEPTED for the first time in the NoMelt runs (log L(true)
  287,610.1 -> 287,613.0); without the move it was rejected (dL -764..-11);
- per ensemble shallow (7-60 km) xi errors -0.061..+0.009 and deep (160-250 km) +0.018..+0.075 (without:
  -0.088..-0.014 / +0.032..+0.090), still correlated at r = -0.90 (-0.93): the ensembles sit on the same
  ridge but moved along it toward the truth (ensembles 1, 5, 9 near it); spread across ensembles std
  0.022 / 0.018 (0.026 / 0.020);
- within-ensemble posterior std of the band-mean xi 0.0082 shallow / 0.0060 deep (without 0.0099 / 0.0112):
  each chain does not wander further along the ridge in the sampling phase; R-hat is higher, the 5-95 %
  ranges narrower (xi width 0.059 against 0.084);
- learned direction: the leading covariance eigenvalue peaked at 42-214 (scaled units) during the burn-in,
  while the chains travelled, then fell as the chains settled (0.13-132 at the end of the burn-in); the
  xi part of the frozen leading eigenvector carries 37-91 % of its norm and is aligned with the offline
  ridge direction (PC1 of the ensemble-mean xi profiles, results/ridge_offline_nomelt2g_x03_taudj_sx;
  a diagnostic only, not used by the sampler) at |cos| 0.07-0.83 (median 0.42): the frozen directions
  are each chain's local spread at the end of the burn-in, not the global ridge;
- cost: burn-in 5.3 s per iteration (5.1 without the move).
Reading: the joint move helps the burn-in: the chains travel along the Vsv + xi ridge while the learned
covariance is wide, end higher in log L and closer to the truth on average, and the reference update is
accepted. In the sampling phase the frozen directions only reflect each chain's local spread, so the
chains do not mix along the ridge (R-hat higher, posteriors narrower). Next: line2g_x03_taudj_sx_jb (line
geometry, joint_mode 'both' with the sampler's local Hessian trade-off, joint_nT 3 pooling the 3 coolest
temperatures).
