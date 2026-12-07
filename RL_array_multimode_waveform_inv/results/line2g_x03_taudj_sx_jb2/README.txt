Project line2g_x03_taudj_sx_jb2
  run tag _line2g_x03_taudj_sx_jb2, sampler pt, archived 2026-12-07 11:25 from <scratch>/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj_sx_jb2.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_sx_jb2_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj_sx_jb2');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj_sx_jb2', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
Rerun of line2g_x03_taudj_sx_jb with the Hessian Laplace widths fixed (joint_move.m, commit 4fad2a2):
line2g_x03_taudj_sx plus the learned joint Vsv + xi move ('p_joint' 0.4, joint_mode 'both', joint_nT 3):
40 % of the structural moves shift the Vsv and xi control values together along (a) the 4 leading
eigenvectors of the covariance of the last 300 states of the 3 coolest temperatures, or (b) the
eigenvectors of the sampler's own finite-difference log-posterior Hessian at the T = 1 state, with
separately adapted steps; learned in the burn-in only, then frozen. Run script queue_line2g_x03_taudj_sx_jb2.sh.

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                              vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03_taudj_sx          77 %  58 %  59 %  1.76/1.86/1.96     1.051 [1.028-1.070]   1.052 [1.039-1.068]   1.037 [1.023-1.056]
  line2g_x03_taudj_sx_jb       72 %  49 %  47 %  1.78/1.67/2.22     1.057 [1.036-1.070]   1.050 [1.042-1.064]   1.037 [1.023-1.055]
  line2g_x03_taudj_sx_jb2      75 %  54 %  64 %  2.10/2.06/2.30     1.068 [1.053-1.078]   1.052 [1.043-1.061]   1.026 [1.007-1.052]
Mean |err| Vsv 0.028, Vsh 0.040, xi 0.012 (without the move 0.023 / 0.055 / 0.020; jb 0.021 / 0.049 / 0.021).
- joint move: Hessian directions now have Laplace widths 0.004-15 scaled units; the hess step settled at
  3.1-12.2 (jb: at the cap 1000); acceptance at T = 1 over the whole run hess 26-36 %, cov 8-18 %
  (cov step 0.44-1.07); 6-10 Hessian and 4 cov directions per ensemble at the end of burn-in;
- reference update at the end of burn-in accepted (log L(true) 64,110 -> 65,684);
- chain median log L 64,367-65,014, gap to the truth 669-1,317 (without the move 1,214-2,013; jb
  1,013-1,576; different updated references, so the gaps compare, not the values);
- per ensemble shallow (7-60 km) xi errors -0.023..+0.001 (mean -0.009) and deep (160-250 km)
  +0.008..+0.051 (mean +0.025); without the move -0.044..-0.008 (mean -0.026) / +0.024..+0.051 (+0.036);
  r = -0.69; spread across ensembles std 0.007 / 0.013 (0.012 / 0.009); within-ensemble std of the band
  means 0.0028 / 0.0060 (0.0044 / 0.0047);
- cost: Hessians 14-17 s each (5 per burn-in); burn-in wall time about 1.5 s per iteration with 4
  ensembles in parallel (jb 1.15, baseline 1.05; partly machine load).
Reading: with working Hessian directions the ensembles move clearly further along the shallow/deep xi
trade-off toward the truth: the smallest gap of the three runs, xi |err| 0.012 (from 0.020), xi coverage
64 %, shallow xi 1.068 vs true 1.077. The ensembles still do not agree with each other (R-hat 2.1-2.3) and
each one's posterior is narrow: the move speeds up the burn-in descent along the ridge but the frozen local
directions do not make the chains mix across ensembles. Vsv is slightly worse (|err| 0.028, wider 5-95 %).
