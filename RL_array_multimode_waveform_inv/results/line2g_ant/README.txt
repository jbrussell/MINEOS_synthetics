Project line2g_ant
  run tag _line2g_ant, sampler pt, archived 2026-12-02 20:07 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_ant.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_ant_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_ant');          % the exact options of this run
  >> opt = load_project('line2g_ant', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script (queue_line2g_ant.sh) only. ---
Line test 2g (tau fixed at the truth, 4 ensembles, exact 2g options) + Love ambient-noise phase velocities as
a step-2 dispersion data set (opt.s2_disp_sets; s2d_setup.m): Love branch 0 at 5, 6, 7 s, synthetic from the
true model (MINEOS) with 0.5 % errors and noise (seed 1: (true - data)/sd = 2.7, 0.7, -1.5), own MINEOS kernels
(the periods are far below the 17-112 s waveform band), its own sampled error scale (0.1-10).
- linearization at 5-7 s is accurate: linearized true model - exact MINEOS = +0.16 %.
- the reference update at the end of burn-in was REJECTED (dL -16, -1135, -1172, -1338; in line2g it was
  accepted, +1796), so the run kept the step-1 reference and had no second burn-in.
Result (truth log L 62 960.5 incl. the dispersion term; median log L per ensemble 61 441-63 290):
  xi bands 1.070 [1.055-1.087] / 1.057 / 1.009 / 0.995 (true 1.077/1.064/1.001/1.001; line2g 1.068/1.057/1.028/1.005)
  coverage xi 92 % (line2g 74), vsv 86 % (65), vsh 88 % (53); mean|err| xi 0.010 (0.012), vsv 0.042 (0.030),
  vsh 0.041 (0.049); R-hat median xi 2.81 (1.91): the ensembles differ more, the pooled posterior is wider.
  dispersion set: posterior mean 1.1-1.3 % slower than the truth at 5-7 s; error scale median 3.1 (the
  ensembles down-weight the three data rather than fit them).
Per ensemble (xi 7-60 km; Vsh, Vsv 7-30 km error; 5-7 s Love prediction - truth; Love branch 1 error at 16/20 s;
median log L; error scale):
  1: 1.077; -1.0, -1.2 %; -1.5..-1.8 %; -0.20/-0.04 %; 62 490; 3.2
  2: 1.064; -3.5, -1.5 %; -2.4..-3.2 %; -0.59/-0.09 %; 61 821; 5.5
  3: 1.055; +0.1,  0.0 %; +0.5..+0.6 %; -0.09/-0.03 %; 63 421; 2.9   (best log L, above the truth's)
  4: 1.078; +0.6, -0.3 %; -0.9..-1.0 %; -0.02/-0.02 %; 62 232; 1.7
Reading: the Love branch 1 at 16-20 s is close to the truth in every ensemble (line2g10: up to -1.5 % at 16 s),
and the deep xi band improved (1.009 vs 1.028), but the pooled shallow xi is unchanged (1.070 vs 1.068). Three
phase velocities carry a few tens of log-likelihood units against waveform log L differences of ~1000 between
ensembles, and the sampled error scale lets an ensemble discount them (scale 1.7-5.5), so they do not pull the
ensembles out of their modes. Next: the error scale fixed at 1 (range [1 1]) and/or more periods (e.g. 5-12 s).
