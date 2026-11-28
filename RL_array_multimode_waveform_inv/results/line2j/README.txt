Project line2j
  run tag _line2j, sampler pt, archived 2026-11-28 14:05 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2j.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2j_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2j');          % the exact options of this run
  >> opt = load_project('line2j', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings and parameters only (chains, prep and data files stay in the
working directory; *.mat files are not tracked). ---
Single-event line test 2j (free-tau pair with 2i): as 2i but update_ref 'lin_burnin': 2 linearization updates,
then the full waveform reference update (MINEOS + idagrn6) after the last burn-in stage, from the mean of 40 late
burn-in samples; kept as 'lin' if rejected.
Reference update ACCEPTED (first accepted full update with tau free): logL change of the end-of-burn-in states
[-961 184 781 770]; logL of the true structure 61678.6 -> 64621.1 (+2943).
Result: xi 1.049/1.057/1.046/1.015 (2i 1.042/1.064/1.045/1.015; 2g with tau fixed 1.068/1.057/1.028/1.005);
truth in the xi 5-95 % band 80 % (2i 75 %); R-hat xi median 2.55. Median logL per ensemble 61.9-63.6k, all below
the truth 64.6k (the likelihood bias is gone, as in 2g; the sampler has not reached the maximum). Cycle shifts of
the recovered tau: none (2i: 4 of 8 records); rms |B| difference [0.11 0.42 0.31 0.21] (2i [0.58 0.92 0.19 0.11]).
Love fundamental still splits into groups (~+2.2 truth, ~+2.7 and ~+3.4 % at 15 s); the deep xi excess
(160-250 km 1.046) is not reduced, unlike 2g. The update came from a burn-in mean that was itself off, and the
chains did not move far from their burn-in states afterwards.
