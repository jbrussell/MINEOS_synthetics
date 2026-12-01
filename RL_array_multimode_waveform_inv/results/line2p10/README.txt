Project line2p10
  run tag _line2p10, sampler pt, archived 2026-12-01 01:01 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_line150/'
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
  prepfile             = 'prep_line2p.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line150/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2p10.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2p10_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2p10');          % the exact options of this run
  >> opt = load_project('line2p10', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script (queue_line10.sh) only (chains,
prep and data files stay in the working directory; *.mat files are not tracked). ---
Line test 2p with 10 ensembles (nens 10), otherwise the exact options of results/line2p: tau free (spec_Kt 4),
B free (spec_K 6), arrival angles held at ~0 (dth priors 0.01 deg), frequency band to 170 s, update_ref
'lin_burnin' with restart 'refT1_TNjitter' and a second burn-in of 375. All 10 ensembles at once, single-threaded BLAS.
Reference update: log L(true) 81145.4 -> 83567.9 (+2422; line2p 4 ens: +2579).
Result (truth log L 83567.9; median log L per ensemble 80 970-83 422, all below the truth):
  xi bands 1.038 [1.019-1.070] / 1.060 / 1.039 / 1.005 (true 1.077/1.064/1.001/1.001;
    line2p 1.050 [0.949-1.094] / 1.057 / 1.034; user's 10-ensemble 2p: shallow 1.012 [0.953-1.045])
  coverage xi 58 % (line2p 81 %, user's 10-ens 47 %), vsv 85 % (84), vsh 53 % (62)
  5-95 width xi 0.048 (line2p 0.077), mean|err| xi 0.024 (0.019); R-hat median/max xi 1.72/2.57 (1.37/1.92)
  noise sigma/sigma_true 1.66 (L) 1.36 (R) (line2p 1.38/1.59)
Per ensemble (xi 7-60 / 60-160 / 160-250 km; median log L; Love fundamental error at 16 s / 30 s):
   1: 1.032 / 1.069 / 1.034;  80 970; +1.1 / +0.36 %
   2: 1.050 / 1.065 / 1.029;  82 580; +0.9 / +0.44 %
   3: 1.046 / 1.066 / 1.025;  83 066; +1.2 / +0.59 %
   4: 1.060 / 1.048 / 1.029;  82 419; +0.7 / +0.19 %
   5: 1.044 / 1.061 / 1.030;  82 167; +0.8 / +0.26 %
   6: 1.029 / 1.061 / 1.042;  82 896; +1.1 / +0.29 %
   7: 1.018 / 1.063 / 1.060;  81 556; +1.3 / +0.35 %
   8: 1.043 / 1.055 / 1.040;  82 314; +0.9 / +0.28 %
   9: 1.037 / 1.048 / 1.033;  82 571; +0.5 / -0.06 %
  10: 1.026 / 1.073 / 1.037;  82 115; +1.1 / +0.39 %
  (Rayleigh fundamental within 0.15 % below 60 s in all ensembles; up to -0.9 % at 140-170 s in ensemble 7.)
Reading: unlike the user's run, no ensemble went below xi 1 in the shallow band (1.018-1.060), but none reached
the truth (1.077) either: every ensemble has a Love fundamental 0.5-1.3 % fast at 16 s, and the shallow xi deficit
tracks it. With tau free, the short-period Love phase can be absorbed partly by tau, so the data do not pin the
shallow Love velocity; all ensembles land on the fast-Love / low-xi side and below the truth's log L (by 150-2 600),
i.e. the sampler has not found the true mode. Ten ensembles narrowed rather than widened the pooled shallow
interval here (width 0.048 vs 0.077), so coverage fell to 58 %.
