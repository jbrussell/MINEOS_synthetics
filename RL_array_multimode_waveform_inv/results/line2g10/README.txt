Project line2g10
  run tag _line2g10, sampler pt, archived 2026-11-30 22:40 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g10.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g10_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g10');          % the exact options of this run
  >> opt = load_project('line2g10', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script (queue_line10.sh) only (chains,
prep and data files stay in the working directory; *.mat files are not tracked). ---
Line test 2g with 10 ensembles (nens 10), otherwise the exact options of results/line2g: event 201210280304A,
41-station line, step-1 isotropic reference, tau held at the true path delays (fix_tau), B free, arrival angles
held at ~0 (dth priors 0.01 deg), random prior starts, update_ref 'burnin'. All 10 ensembles run at once with
single-threaded BLAS (~3 s per iteration each; ~1.3 h in all).
Reference update at the end of burn-in (mean of 300 late burn-in samples of all 10 ensembles): accepted, but
log L(true) 62953.9 -> 63142.4 (+188; line2g with 4 ensembles: +1796): the 10-ensemble mean is a blurrier model.
Result (truth log L 63142.4 under the updated reference; median log L per ensemble 61 364-64 428):
  xi bands 1.052 [1.018-1.079] / 1.050 / 1.036 / 1.010 (true 1.077/1.064/1.001/1.001;
    line2g 1.068/1.057/1.028/1.005; line2b 1.070/1.047/1.016/0.993)
  coverage xi 76 % (2g 74, 2b 82), vsv 85 % (65, 86), vsh 74 % (53, 83)
  5-95 widths xi 0.060 (2g ~0.04), mean|err| xi 0.020 (2g 0.012, 2b 0.012)
  R-hat median/max xi 1.91/4.37 (2g 1.91/5.09)
  noise sigma/sigma_true 2.48 (L) 3.17 (R) (2g 2.38/2.82)
Per ensemble (xi 7-60 / 60-160 / 160-250 km; median log L; noise sigma ratio L, R; Love fundamental error range):
   1: 1.061 / 1.047 / 1.028;  62 873; 4.7, 4.0; -0.16..+0.10 %
   2: 1.078 / 1.042 / 1.018;  62 635; 3.9, 4.4; -0.46..-0.25 %
   3: 1.050 / 1.050 / 1.039;  63 355; 1.9, 2.4; -0.10..+0.31 %
   4: 1.075 / 1.046 / 1.006;  63 616; 1.4, 3.4; -0.06..+0.04 %
   5: 1.052 / 1.055 / 1.046;  64 428; 1.35, 1.34; +0.19..+0.99 %
   6: 1.024 / 1.061 / 1.052;  62 494; 1.5, 2.7; +0.40..+1.44 %
   7: 1.047 / 1.048 / 1.035;  63 072; 2.7, 4.0; -0.15..+0.17 %
   8: 1.060 / 1.051 / 1.034;  61 365; 4.0, 5.0; -0.09..+0.35 %
   9: 1.057 / 1.026 / 1.048;  63 286; 2.0, 1.75; -0.57..-0.29 %
  10: 1.018 / 1.074 / 1.054;  61 811; 1.6, 3.4; +0.82..+1.92 %
  (Rayleigh fundamental within 0.4 % in all ensembles.)
Reading: with tau known, shallow xi stays above 1 in every ensemble (1.018-1.078; the user's tau-free 2p with 10
ensembles: 0.96-1.045), and 4 of 10 are within 0.02 of the truth. The low-xi ensembles (6, 10) are the ones with a
fast Love fundamental at short periods (+1 to +2 % at 16-25 s), the same trade-off seen in 2f/2g. Ten ensembles
widen the pooled posterior and raise coverage, but they do not mix any better (R-hat unchanged, swap rates 0-3 %),
and the reference made from their mean is worse than 2g's, which pulls the pooled shallow xi down to 1.052.
Equal-weight pooling over unmixed ensembles includes ensembles far below the best log L (8 and 10, ~2 600-3 000
below ensemble 5).
