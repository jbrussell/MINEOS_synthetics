Project line2i
  run tag _line2i, sampler pt, archived 2026-11-28 14:09 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2i.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2i_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2i');          % the exact options of this run
  >> opt = load_project('line2i', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings and parameters only (chains, prep and data files stay in the
working directory; *.mat files are not tracked). ---
Single-event line test 2i (free-tau pair with 2j): as test 2b (step-1 isotropic reference, B free, arrival angles
held at ~0, random prior starts) but tau FREE (no fix_tau); update_ref 'lin' (3 linearization updates, step-1
waveform reference kept).
Result: xi 1.042/1.064/1.045/1.015 (true 1.077/1.064/1.001/1.001); truth in the xi 5-95 % band for 75 % of the
profile; R-hat xi median 2.00. Median logL per ensemble 60.9-62.6k vs truth 61678.6 (at the step-1 reference the
truth is below three of four ensembles: biased likelihood, as in 2b). Cycle shifts of the recovered tau: branch 0
2/2 records, branch 1 1/2, branch 2 1/2, branch 3 0/2; rms |B| difference vs the true-structure fit
[0.58 0.92 0.19 0.11]. Love fundamental: three groups at +2.0-2.3 (truth), ~+2.8 and ~+3.3 % (fast at 15 s).
(The nuisance figure first failed when all Love records of a branch were cycle-shifted; fixed in
plot_nuisance_truth.m, D4 rerun.)
