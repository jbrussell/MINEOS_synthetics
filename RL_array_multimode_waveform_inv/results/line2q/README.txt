Project line2q
  run tag _line2q, sampler pt, archived 2026-11-29 03:44 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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
  spec_K               = 6
  spec_Ka              = 2
  spec_Kt              = 4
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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2q.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2q_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2q');          % the exact options of this run
  >> opt = load_project('line2q', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script (queue_line2q.sh) only (chains,
prep and data files stay in the working directory; *.mat files are not tracked). ---
Single-event line test 2q: 2l (same data, band 17-112 s for both wave types) with spec_K 6 and spec_Kt 4, the
nuisance bases of 2p. Purpose: separate the effect of the larger bases from that of 2p's wider Rayleigh band.
Full update accepted: log L(true) 65556.2 -> 65980.9; end-of-burn-in logL change [29 866 213 470].
Median logL per ensemble 65.3-66.0k vs truth 65981.
Result vs 2l (K4/Kt3, same band) and 2p (K6/Kt4, Rayleigh to 150 s):
  xi bands 1.035/1.057/1.038/0.998 (2l 1.047/1.065/1.037/1.004; 2p 1.050/1.057/1.034/1.012; true 1.077/1.064/1.001/1.001)
  coverage xi 27 % (2l 63, 2p 81), vsv 66 % (63, 84), vsh 24 % (42, 62)
  5-95 widths xi 0.029 (2l 0.036, 2p 0.077), vsv 0.073 (0.062, 0.119), vsh 0.071 (0.095, 0.208)
  R-hat median/max xi 1.91/4.49 (2l 1.58/3.57, 2p 1.37/1.92)
  noise sigma/sigma_true 1.44 (L) 1.15 (R) (2l 1.62/1.76, 2p 1.38/1.59)
  no whole-cycle tau shifts
  Rayleigh fundamental: right to 60 s; at 70-112 s splits into a fast and a slow branch (as 2l).
  Love fundamental: two groups, still fast at 16-30 s (+2.5 to +2.9 vs +2.0 %).
  Rayleigh overtones: several groups at 15-60 s; overtone 1 slow-biased (above the truth) at 20-50 s.
Reading: the larger bases alone do not reproduce 2p. On the 2l band they fit the noise better (sigma ratios
fall) but the posteriors are narrower, cover the truth less and mix worse. 2p's better calibration comes from
the wider Rayleigh band (with K6/Kt4 needed only to fit that band).
