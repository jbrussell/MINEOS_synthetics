Project line2o
  run tag _line2o, sampler pt, archived 2026-11-28 22:11 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2o.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2o_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2o');          % the exact options of this run
  >> opt = load_project('line2o', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings and parameters only (chains, prep and data files stay in the
working directory; *.mat files are not tracked). ---
Single-event line test 2o: 2n + s2_disp (step-1 dispersion data, T 20-106 s, sigma 0.25 %, joint in step 2) at
weight 1. First update run with s2_disp; the update safeguards count the dispersion term (commit 47569f2).
Full update accepted: log L(true) 61759.7 -> 65257.1; end-of-burn-in logL change [1061 591 1641 1099].
Median logL per ensemble 65.24-65.68k vs truth 65257 (3 of 4 ensembles above the truth).
Result vs 2n (same without s2_disp) and 2l:
  xi bands 1.007/1.063/1.049/1.006 (2n 1.039/1.065/1.037/0.994; 2l 1.047/1.065/1.037/1.004;
    true 1.077/1.064/1.001/1.001): lid anisotropy lost, 160-250 km too high; 5-95 % bands narrow (xi width 0.030)
  coverage xi 34 % (2n 61), vsv 47 % (47), vsh 22 % (46)
  R-hat median/max: xi 3.83/34.2, vsv 3.62/59.0, vsh 3.29/40.0 (2n 1.80/2.69, 1.61/2.90, 2.00/5.78): the
    ensembles end in different, narrow modes; dispersion R-hat max per mode up to 12.6 (L) and 18.0 (R)
  noise sigma/sigma_true 1.08 (L) 1.92 (R) (2n 1.21/1.80), r 0.67/0.86
  Love fundamental: improved, one band around the truth (+1.9 to +2.5 % at 16-25 s, truth +2.0 to +2.2 %;
    2n two groups at +2.6/+3.2 %); branch-0 whole-cycle tau shifts 1 of 2 records (2n 2 of 2)
  Rayleigh fundamental: unchanged to 40 s; 50-80 s now near the truth (-0.12 to -0.16 %), but 100-106 s still
    slow (-0.17 to -0.4 % vs truth +0.05 to +0.1 %): the dispersion term at sigma 0.25 % costs little there
  Rayleigh overtones 1-3: separate narrow groups (one per ensemble), several far from the truth.
Reading: the dispersion term helps the fundamental modes (Love fundamental, Rayleigh fundamental at 50-80 s)
but does not fix the longest periods, and the posterior is much less well mixed: each ensemble sits in its own
narrow mode with logL above the truth's, and xi is worse. Not an improvement over 2l overall.
