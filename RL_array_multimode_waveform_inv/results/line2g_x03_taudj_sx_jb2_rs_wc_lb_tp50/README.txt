Project line2g_x03_taudj_sx_jb2_rs_wc_lb_tp50
  run tag _line2g_x03_taudj_sx_jb2_rs_wc_lb_tp50, sampler pt, archived 2026-12-25 00:54 from <scratch>/work/RL_array_multimode_waveform_inv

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
  smooth_sig           = [0.0002 9e-05]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_line2_x03.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sx_jb2_rs_wc_lb_tp50.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sx_jb2_rs_wc_lb_tp50_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sx_jb2_rs_wc_lb_tp50');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sx_jb2_rs_wc_lb_tp50', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data

--- Repository copy: figures (with record_sections/), summary, settings, parameters, step1 and the run script only. ---
Test 2 (time-shift prior): line2g_x03_taudj_sx_jb2_rs_wc_lb (the line run with the current defaults) with tau_prior
50 s instead of 15 s. Motivation: the true Love delays relative to the step-1 reference (about -20 s on the line)
are larger than the 15 s prior std. Run script queue_line_tp50.sh.

Run in a new container: MINEOS and idagrn6 rebuilt for Linux (idagrn6 linked against a minimal SAC writer), and
the line data (A0-A3, ASWMS_line/) and prep_line2_x03.mat rebuilt there. The log L(true) printed at the setup is 94
lower than D4's recomputation in this container (D4's value at the original reference reproduces the archived NoMelt
run exactly, 287,610.1, on the archived data), so the D4 values (summary.txt) are the ones to compare across runs.

- log L(true) at the setup: 64441.4 with tau_prior 50, 64015.4 with tau_prior 15 (same data and toolchain): +426
  (D4: 64,536 vs 64,110 archived),
  i.e. the 15 s prior penalises the true path delays.
- both linearization updates done; full update accepted (log L(true) 64,536 -> 66,400; end-of-burn-in states +806
  to +888); restart in all 4 ensembles.

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001 / 1.001):
                         vsv   vsh   xi    R-hat vsv/vsh/xi  xi 7-60 km           60-160               160-250              250-350
  ..._lb      (tau 15)   67 %  44 %  73 %  1.47/1.28/1.36    1.069 [1.064-1.075]  1.056 [1.048-1.065]  1.018 [1.007-1.030]  0.999 [0.988-1.004]
  ..._lb_tp50 (tau 50)   67 %  43 %  56 %  1.20/1.31/1.45    1.072 [1.057-1.079]  1.049 [1.041-1.055]  1.020 [1.012-1.029]  0.995 [0.977-1.007]
Mean |err| Vsv / Vsh / xi: 0.025 / 0.036 / 0.012 (tau 15: 0.023 / 0.032 / 0.009).
5-95 % width Vsv / Vsh / xi: 0.061 / 0.070 / 0.027 (tau 15: 0.036 / 0.057 / 0.025).
Gap to log L(true), per chain: 703-1,438 (tau 15: 829-1,265).

Time shifts (D4 fig 9; truth = MINEOS path delay relative to the UPDATED reference, projected on the tau basis):
after the full reference update the true delays are small (|tau| <= 3 s for every term), so the 15 s prior no
longer binds after burn-in. With 50 s, one Rayleigh fundamental record (the one already shifted by a whole cycle)
drifts along a constant/linear trade-off to about -8 / +10 s (truth ~0 / ~1 s), and the fit at the true structure
does the same (-10 / +12 s): the wider prior frees a near-null direction rather than improving the delays. tau rms
error by branch, constant term: [5.55 1.20 1.24 1.98] s (tau 15: [1.56 1.22 1.88 2.12]); without that record the
two runs are similar.

Reading: the wider prior helps the true model at the original reference (+426 log L) but changes little once the
reference has been updated; the structure is about as good (Vsv and Vsh coverage unchanged, Vsv R-hat better, xi
coverage and the 60-160 km band a little worse, posteriors wider). No case for changing the default tau_prior 15.
