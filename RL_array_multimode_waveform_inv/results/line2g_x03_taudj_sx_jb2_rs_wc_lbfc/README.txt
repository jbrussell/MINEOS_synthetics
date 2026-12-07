Project line2g_x03_taudj_sx_jb2_rs_wc_lbfc
  run tag _line2g_x03_taudj_sx_jb2_rs_wc_lbfc, sampler pt, archived 2026-12-07 22:40 from <scratch>/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sx_jb2_rs_wc_lbfc.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sx_jb2_rs_wc_lbfc_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sx_jb2_rs_wc_lbfc');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sx_jb2_rs_wc_lbfc', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
line2g_x03_taudj_sx_jb2_rs_wc_lb (best line setup + update_ref 'lin_burnin', lin_updates 3) with frequency
continuation of the burn-in, fcont_burn [50 25 0]: burn-in stage 1 on data low-passed at 50 s, stage 2 at 25 s,
stage 3 full band (each 250 iterations), linearization updates after stages 1 and 2, the full update after stage
3, restart with a 375-iteration second burn-in, sampling on the full band. Run script queue_line_lb_fc_b16.sh
(second of three runs). The container restarted during stage 2; the run resumed from its stage-2 checkpoints.
- full update accepted (log L(true) 64,110 -> 66,374; end-of-burn-in states +739 to +904); restart in all 4.

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001 / 1.001):
                                   vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km   60-160   160-250   250-350
  line2g_x03_taudj_sx_jb2_rs_wc     66 %  32 %  79 %  1.62/1.42/1.70     1.070        1.055    1.017     1.002
  line2g_x03_taudj_sx_jb2_rs_wc_lb  67 %  44 %  73 %  1.47/1.28/1.36     1.069        1.056    1.018     0.999
  line2g_x03_taudj_sx_jb2_rs_wc_lbfc 45 % 29 %  57 %  1.65/1.18/1.30     1.072        1.055    1.021     0.990
Mean |err| over the profile Vsv 0.029, Vsh 0.033, xi 0.015 (lb 0.023 / 0.032 / 0.009).
Per ensemble, bands 7-250 km (ridge_check3.txt): xi -0.004 / +0.020, mean |band error| 0.011; Vsv -0.018 / +0.001,
0.009; gap 1,180-1,253 (lb: xi -0.007 / +0.017, 0.010; Vsv -0.018 / +0.006, 0.010; gap 829-1,265).
Joint move at T = 1: cov 4-16 %, hess 19-23 %.
Reading: within 7-250 km about as good as lb (ensembles agree well, R-hat xi 1.30, Vsh 1.18), but worse below
250 km (xi 0.990 vs 1.001) and in coverage (Vsv 45 %, xi 57 %): the posteriors are narrow and slightly off, and
the best fits are not as good as lb's (gap 1,180 vs 829). No gain from the frequency continuation here.
