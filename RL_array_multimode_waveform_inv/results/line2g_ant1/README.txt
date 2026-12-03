Project line2g_ant1
  run tag _line2g_ant1, sampler pt, archived 2026-12-03 13:41 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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
  smooth_sig           = [0.0002 0.0002]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_line2.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_ant1.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_ant1_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_ant1');          % the exact options of this run
  >> opt = load_project('line2g_ant1', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script (queue_line2g_ant1.sh) only. ---
As line2g_ant (2g + Love branch 0 at 5/6/7 s, 0.5 % errors and noise, seed 1, own kernels) but the error scale
of the Love set FIXED at 1 (opt.s2_disp_sets.range = [1 1]).
- reference update at the end of burn-in ACCEPTED (dL -889, +1340, +1916, -379; line2g_ant: rejected).
Result (vs line2g_ant): xi bands 1.039 [1.026-1.066] / 1.064 / 1.032 / 1.005 (true 1.077/1.064/1.001/1.001;
  line2g_ant 1.070/1.057/1.009/0.995); coverage xi 67 % (92), vsv 52 % (86), vsh 49 % (88); R-hat xi 2.45.
- Love 5-7 s: posterior mean 1.7-2.4 % slower than the truth ((pred - data)/sd -0.7, -3.5, -6.4) even with the
  scale fixed; per ensemble -1.0..-3.7 %. Forcing full weight did not pull the ensembles to the truth: the three
  data are worth a few tens of log L units against waveform differences of ~1000 between modes, and the
  shallow xi got worse (1.039).
