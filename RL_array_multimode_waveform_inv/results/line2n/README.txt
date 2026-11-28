Project line2n
  run tag _line2n, sampler pt, archived 2026-11-28 20:56 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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
  smooth_sig           = [0.0002 0.0002]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_line2.mat'

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2n.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2n_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2n');          % the exact options of this run
  >> opt = load_project('line2n', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings and parameters only (chains, prep and data files stay in the
working directory; *.mat files are not tracked). ---
Single-event line test 2n: 2l + frequency continuation. tau free, update_ref 'lin_burnin' with fcont_burn
[40 25 0] (burn-in stage 1 low-passed at 40 s, stage 2 at 25 s, stage 3 full band), full reference update after
the burn-in, pt_restart 'refT1_TNjitter' with pt_restart_noise (burn-in sigma, rho kept), pt_burn2 375, 750
sampling iterations. (Interrupted by a container restart in stage 1, resumed from the checkpoints.)
Full update accepted: log L(true) 61678.6 -> 64499.3; end-of-burn-in logL change [-1143 475 342 658].
Median logL per ensemble 64.06-64.46k vs truth 64499 (2l: 63.98-64.62k vs 64621).
Result vs 2l (no continuation) and 2m (continuation, step-1 reference):
  xi bands 1.039/1.065/1.037/0.994 (2l 1.047/1.065/1.037/1.004; 2m 1.014/1.068/1.042/1.007;
    true 1.077/1.064/1.001/1.001); coverage xi 61 % (2l 63, 2m 64), vsv 47 % (2l 63, 2m 78), vsh 46 % (2l 42, 2m 39)
  R-hat median/max: xi 1.80/2.69 (2l 1.58/3.57), vsv 1.61/2.90 (2l 1.50/2.30), vsh 2.00/5.78 (2l 1.78/4.09)
  noise: sigma/sigma_true 1.21 (L) 1.80 (R) (2l 1.62/1.76), r 0.69/0.80 (2l 0.72/0.75)
  Love fundamental: two separate groups, +2.6 % and +3.2 % at 16 s vs truth +2.0 % (both fast; 2l one group
    ~1.3 % fast); branch-0 tau shifted by whole cycles in 2 of 2 records (k = -1, 2; 2l 0 of 8 records)
  Rayleigh fundamental: good to ~40 s, then too slow at 50-100 s (-0.2 to -0.35 % vs truth -0.12 to +0.1 %),
    the long-period problem 2o (s2_disp) targets.
Reading: continuation before the full update does not improve on 2l. The burn-in ends with the branch-0 tau in
another whole cycle, which trades off with a faster Love fundamental. The continuation smooths the burn-in, but
the restart and second burn-in after the update are full band and still lock in two Love-fundamental modes.
