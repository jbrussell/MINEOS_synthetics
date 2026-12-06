Project nomelt2g_x03_taudj_sx
  run tag _nomelt2g_x03_taudj_sx, sampler pt, archived 2026-12-06 14:42 from <work dir>

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_nomelt/'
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
  spec_Kt              = 5
  update_ref           = 'burnin'
  lin_updates          = 3
  smooth_sig           = [0.0002 9e-05]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_nomelt2_x03.mat'
  exclude_events       = {'201210091232A', '201204210116A', '201203140908A'}

Synthetic data (A0, ASWMS_nomelt/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_nomelt2g_x03_taudj_sx.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_nomelt2g_x03_taudj_sx_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('nomelt2g_x03_taudj_sx');          % the exact options of this run
  >> opt = load_project('nomelt2g_x03_taudj_sx', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

NoMelt version of line2g_x03_taudj_sx: the same options (tau sampled, x03 step-1 reference, step-1
ambient-noise dispersion sets, smooth_param 'vsv_xi' [2e-4 9e-5], xi-toward-1 prior on, pt_start
'refT1_TNjitter', update_ref 'burnin', 10 ensembles) but the original NoMelt geometry: 16 stations,
11 events (3 excluded), 22 records, 69,711 samples; and the arrival angles SOLVED FOR (default dth
priors, 5 deg and 5 deg, instead of the line runs' 0.01 deg). log L(true) 287,610.1 (waveforms
287,516.0 + dispersion 94.1).
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                              vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03_taudj_sx         77 %  58 %  59 %  1.76/1.86/1.96     1.051 [1.028-1.070]   1.052 [1.039-1.068]   1.037 [1.023-1.056]
  line2g_x03_taudj_sx_truestart 89 % 91 % 96 %  1.47/1.39/1.42     1.071 [1.052-1.089]   1.056 [1.046-1.068]   1.016 [0.995-1.039]
  nomelt2l (4 ens., older setup) 87 % 60 % 65 %  1.44/1.42/1.40     1.003 [0.860-1.108]   1.077 [1.052-1.102]   1.062 [1.035-1.113]
  nomelt2g_x03_taudj_sx        82 %  69 %  59 %  1.51/1.72/1.73     1.029 [0.987-1.074]   1.051 [1.032-1.077]   1.060 [1.026-1.101]
Mean |err| Vsv 0.030, Vsh 0.083, xi 0.034 (line taudj_sx 0.023 / 0.055 / 0.020; nomelt2l 0.036 / 0.099 / 0.041).
Reference update REJECTED: the end-of-burn-in states fit worse at the updated reference for 8 of 10
ensembles (dL -535..+65); the step-1 reference was kept.
Chain median log L 280,899-282,514 against log L(true) 287,610 (a gap of 5,100-6,700; line taudj_sx
1,200-2,000 with about a third of the data). The sampled noise sigma is 2.9 / 3.6 x sigma_true.
Same xi ridge as the line runs, stronger: per ensemble the shallow (7-60 km) and deep (160-250 km) xi
errors are correlated at r = -0.93 (line runs -0.83); shallow errors -0.014..-0.088, deep +0.032..+0.090.
The best two ensembles in xi (4, 8; mean |err| 0.026, 0.019) are not the best-fitting ones (corr(log L,
xi error) = -0.33; the best fit, ensemble 5, has 0.029).
Arrival angles (truth 0 in these synthetics): Love well recovered (band-mean rms error 0.14 deg; branch 0
0.06 deg); Rayleigh overtones poorly (band-mean rms 1.67 deg, individual records up to 3-5 deg; constant /
linear dth rms error 1.0-1.7 / 1.8-5.0 deg on branches 1-3), truth in the 5-95 % range for only 27-45 %
of the records. The large Rayleigh-overtone dth go with tau whole-cycle shifts: 29 of 88 record-branches
shifted (branch 2: 14 of 22) against 8 when fitting at the true structure (nomelt2l: 11 of 88). So with
many events and free arrival angles the path nuisance (tau cycles, dth) has many more optima, and these,
not only xi, keep the chains thousands of log units below the truth.
Dispersion sets (posterior mean - true): Love 5-7 s -0.26..-0.57 % (the slow bias of the line runs, a
little larger), Rayleigh b1 within 0.13 %, Rayleigh b0 within 0.08 %.
Reading: freeing the arrival angles on the NoMelt geometry works for Love but not for the Rayleigh
overtones, where dth trades off with whole-cycle tau shifts; the structural result has the same
shallow-low / deep-high xi ridge as the line runs. Both point at sampling (mode-finding), now in the
nuisance parameters as well as in xi; the block moves (p_block, line2g_x03_taudj_sx_blk) address only
the xi part.
