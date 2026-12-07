Project line2g_s1R_taudj_sx_jb2
  run tag _line2g_s1R_taudj_sx_jb2, sampler pt, archived 2026-12-07 14:23 from <scratch>/work11/RL_array_multimode_waveform_inv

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
  smooth_sig           = [0.0002 9e-05]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_line2.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_s1R_taudj_sx_jb2.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_s1R_taudj_sx_jb2_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_s1R_taudj_sx_jb2');          % the exact options of this run
  >> opt = load_project('line2g_s1R_taudj_sx_jb2', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
Question: can the inversion do as well as line2g_x03_taudj_sx_jb2 with the older, simpler inputs?
Identical to line2g_x03_taudj_sx_jb2 (joint Vsv + xi move, joint_mode 'both', joint_nT 3, fixed Hessian
widths; smooth_param 'vsv_xi' [2e-4 9e-5]; tau sampled; start 'refT1_TNjitter'; update_ref 'burnin') except:
  - step 1: Rayleigh fundamental-mode phase velocities 20-150 s only, isotropic reference (step1_result.mat,
    RLinv_step1, prep_line2.mat; as the older line2g runs) instead of the Rayleigh + Love + ambient-noise
    step 1 with the xi = 1.03 reference (step1_s1AN_x03, prep_line2_x03.mat);
  - no dispersion data in step 2 (s2_disp_sets = []; jb2 had 3 ambient-noise sets);
  - 4 ensembles instead of 10.
Run script queue_line2g_s1R_taudj_sx_jb2.sh.

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                              vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03_taudj_sx_jb2      75 %  54 %  64 %  2.10/2.06/2.30     1.068 [1.053-1.078]   1.052 [1.043-1.061]   1.026 [1.007-1.052]
  line2g_s1R_taudj_sx_jb2      64 %  44 %  73 %  2.79/2.16/2.07     1.066 [1.062-1.070]   1.057 [1.048-1.075]   1.019 [0.992-1.038]
Mean |err| Vsv 0.032, Vsh 0.039, xi 0.011 (jb2 0.028 / 0.040 / 0.012).
- reference update at the end of burn-in accepted: log L(true) 61,679 -> 65,755 (the isotropic Rayleigh-only
  reference starts ~2,400 lower than the x03 one, 64,110; the update recovers it);
- chain median log L 64,490-65,026, gap to the truth 729-1,265 (jb2 669-1,317);
- per ensemble xi errors (ridge_check_line2g_x03/ridge_check3.txt): shallow mean -0.011, deep +0.018,
  mean |band error| 0.014 (jb2 -0.009 / +0.025 / 0.015; jb2's first 4 ensembles -0.007 / +0.016);
  Vsv shallow -0.017, deep +0.012 km/s, mean |band error| 0.017 (jb2 -0.019 / -0.004 / 0.011);
- joint move at T = 1: hess 21-37 % accepted (step 2.9-10.5), cov 9-18 % (step 0.53-1.07).
Reading: for xi, yes: the run lands at the same place on the shallow/deep trade-off as jb2, so the Love,
ambient-noise and anisotropic-reference information is not what got jb2 there; the joint move is. Vsv is
worse (deep Vsv bias back to +0.012 km/s, coverage 64 %, R-hat 2.8): without dispersion data in step 2 and
with the Rayleigh-only step 1 the Vsv profile is less constrained. With 4 ensembles the coverage and R-hat
numbers are noisier than jb2's (10).
