Project line2m
  run tag _line2m, sampler pt, archived 2026-11-28 17:33 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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
  update_ref           = 'lin'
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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2m.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2m_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2m');          % the exact options of this run
  >> opt = load_project('line2m', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings and parameters only (chains, prep and data files stay in the
working directory; *.mat files are not tracked). ---
Single-event line test 2m: frequency continuation of the burn-in. As 2i (results/line2i: tau free, update_ref
'lin' with 3 linearization updates, step-1 waveform reference kept, random prior starts) with fcont_burn
[40 25 0]: burn-in stage 1 on data low-passed at 40 s, stage 2 at 25 s, stage 3 and the sampling full band.
(The "logL change" of linearization updates 1-2 compares a filtered stage with the full band: not meaningful.)
Result vs 2i: convergence better (R-hat median/max xi 1.71/4.69 vs 2.00/6.38, vsv 1.55/6.55 vs 1.81/23.4;
dispersion R-hat max <= 2.3 vs up to 10.1; Rayleigh fundamental 2.25 vs 10.1). Love fundamental: the three
separate groups of 2i are gone (one broad band, mean ~+0.7 % vs truth at 16 s; truth at its lower edge).
But xi is not better: 1.014/1.068/1.042/1.007 (2i 1.042/1.064/1.045/1.015; true 1.077/1.064/1.001/1.001), lid
anisotropy lost, coverage xi 64 % (2i 75 %), vsh 39 % (2i 58 %); Love overtones 2-3 fast at short periods;
Rayleigh overtones still in separate groups. Whole-cycle tau shifts 5 of 8 records (2i 4 of 8; harmless).
Median logL per ensemble 61.1-62.4k vs truth 61679 (step-1 reference: the truth is not at the maximum, as in 2i).
Reading: continuation helps the sampler (fewer separate modes, better R-hat) but with the step-1 reference the
likelihood itself is biased, so better sampling does not give a better xi; combine with the full reference
update (lin_burnin + pt_restart + pt_restart_noise, as 2l).
