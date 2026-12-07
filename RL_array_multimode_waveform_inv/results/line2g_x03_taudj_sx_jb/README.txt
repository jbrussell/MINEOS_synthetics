Project line2g_x03_taudj_sx_jb
  run tag _line2g_x03_taudj_sx_jb, sampler pt, archived 2026-12-07 09:32 from <scratch>/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sx_jb.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sx_jb_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sx_jb');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sx_jb', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
line2g_x03_taudj_sx plus the learned joint Vsv + xi move ('p_joint' 0.4, joint_mode 'both', joint_nT 3;
joint_move.m with separate adapted steps for the cov and hess directions, commit 2d406b9): 40 % of the
structural moves shift the Vsv and xi control values together along one of (a) the 4 leading eigenvectors
of the covariance of the last 300 states of each of the 3 coolest temperatures, or (b) the eigenvectors of
the sampler's own finite-difference log-posterior Hessian at the T = 1 state (5 hat functions each for
Vsv and xi; burn-in iterations 150, 300, 450, 600, 750), learned in the burn-in only, then frozen.
Everything else as line2g_x03_taudj_sx. Run script queue_line2g_x03_taudj_sx_jb.sh.

BUG in this run (fixed after it, see line2g_x03_taudj_sx_jb2): the Laplace variance of the Hessian
directions was computed as 1/(mu gn^2) instead of gn^2/mu (gn = 80-200, the norm of the direction in
scaled units), so the Hessian directions were 7,000-35,000 times too short in standard deviation. Their
step adapted to its cap (1000) at 86-98 % acceptance and the moves stayed about 10 times too short: in this
run the Hessian moves were small and nearly ineffective; the sampler is still valid (symmetric moves).

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                              vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03_taudj_sx          77 %  58 %  59 %  1.76/1.86/1.96     1.051 [1.028-1.070]   1.052 [1.039-1.068]   1.037 [1.023-1.056]
  line2g_x03_taudj_sx_jb       72 %  49 %  47 %  1.78/1.67/2.22     1.057 [1.036-1.070]   1.050 [1.042-1.064]   1.037 [1.023-1.055]
Mean |err| Vsv 0.021, Vsh 0.049, xi 0.021 (without the move 0.023 / 0.055 / 0.020).
- joint move at T = 1: cov directions 10-23 % accepted (82-121 tries in the burn-in), learned cov step
  0.17-1.07; hess directions 86-98 % accepted, step at the cap (see BUG);
- reference update at the end of burn-in accepted (log L(true) 64,110 -> 65,908; without the move
  -> 66,417);
- chain median log L 64,333-64,896, gap to the truth 1,013-1,576 (without: 64,404-65,203, gap 1,214-2,013;
  the two runs have different updated references, so the gaps, not the values, compare);
- per ensemble shallow (7-60 km) xi errors -0.037..-0.008 and deep (160-250 km) +0.022..+0.052 (without:
  -0.044..-0.008 / +0.024..+0.051), r = -0.86 (-0.69); spread across ensembles std 0.009 / 0.008
  (0.012 / 0.009); within-ensemble std of the band means 0.0057 / 0.0033 (0.0044 / 0.0047);
- cost: burn-in 1.15 s per iteration (1.05 without; the 5 Hessians take about 15 s each).
Reading: as in the NoMelt run (nomelt2g_x03_taudj_sx_jm) the joint move narrows the gap in the burn-in
and the ensembles move slightly along the ridge toward the truth, but the posterior is not wider and
R-hat not better: the frozen cov directions are local; the Hessian directions were ineffective because
of the bug. Rerun with the fix: line2g_x03_taudj_sx_jb2.
