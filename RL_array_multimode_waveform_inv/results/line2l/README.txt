Project line2l
  run tag _line2l, sampler pt, archived 2026-11-28 16:35 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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
  spec_Ka              = 2  (mc)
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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2l.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2l_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2l');          % the exact options of this run
  >> opt = load_project('line2l', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings and parameters only (chains, prep and data files stay in the
working directory; *.mat files are not tracked). ---
Single-event line test 2l: as 2k (2j's burn-in and accepted full reference update, pt_restart 'refT1_TNjitter',
pt_burn2 375) but pt_restart_noise = true: the restarted temperatures keep their burn-in noise sigma, rho.
Result: the chains reach the likelihood of the truth for the first time in a free-tau run: median logL per
ensemble 64.0-64.6k vs truth 64621 (2k 62.9-63.5k, 2j 61.9-63.6k). Noise sigma/sigma_true 1.6-1.8 and r 0.72-0.75
(empirical 0.66; 2k 3.2-4.3 / 0.92-0.98): 2k's noise state was the restart artefact.
xi 1.047/1.065/1.037/1.004 (true 1.077/1.064/1.001/1.001); R-hat xi median/max 1.58/3.57, vsv 1.50/2.30
(best so far); xi 5-95 width 0.036, truth inside 63 % (xi), 63 % (vsv), 42 % (vsh). No cycle shifts in tau.
Love fundamental: ONE group now (the three groups of 2i-2k are gone), but ~1.3 % fast at 15-20 s, truth outside
the 95 % band at the short periods (well fitted above 40 s); Love overtones near the truth, Love 2-3 slightly fast.
So models with log L equal to the truth's sit on a biased Love fundamental: a trade-off in the likelihood (the
short-period Love fundamental against tau/B of branches 0-1: tau linear term rms z 4.6/4.3), not a sampling problem.
