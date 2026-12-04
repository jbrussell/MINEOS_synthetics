Project line2g_x03_tau
  run tag _line2g_x03_tau, sampler pt, archived 2026-12-04 01:34 from <scratch>/work11/RL_array_multimode_waveform_inv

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
  prepfile             = 'prep_line2_x03.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_tau.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_tau_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_tau');          % the exact options of this run
  >> opt = load_project('line2g_x03_tau', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
line2g_x03 (step-2 reference = the x03 step-1 model, 4 ensembles) with tau SAMPLED (fix_tau false) instead of
fixed at the true path delays; everything else as line2g_x03. Run script queue_line2g_x03_tau.sh.
- reference update at the end of burn-in REJECTED (dL +6 -1511 -386 +419, mean -368): reference kept.
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                 vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03     81 %  73 %  93 %  3.17/3.33/3.48     1.072 [1.064-1.083]   1.053 [1.021-1.087]   1.022 [0.999-1.038]
  line2g_x03_e10 89 %  81 %  87 %  1.86/1.62/1.41     1.051 [1.016-1.083]   1.063 [1.035-1.089]   1.036 [1.013-1.055]
  line2g_x03_tau 83 %  77 %  42 %  1.82/2.34/1.93     1.054 [1.010-1.087]   1.047 [1.031-1.062]   1.033 [1.011-1.066]
Vsv mean |err| 0.023 (x03 0.030), Vsh 0.055 (0.031), xi 0.020 (0.010). Median logL per ensemble 62933-64253, true
model 64015: ensembles 1 and 2 fit BETTER than the true structure (with its fitted nuisances).
Recovered tau: 4 of 8 records shifted by whole cycles (k = -1, 1, 2), which the waveforms cannot tell apart;
after removing them the rms errors are 1-15 s and the truth is mostly outside the 5-95 % range for branches 2-3.
Reading: with tau free the absolute source-to-array phase is no longer known, so tau trades off against the
average structure (the model enters only through moveout across the array). The structure is then fitted about
as well as the truth with wrong delays: Vsv stays good, but Vsh and xi lose the oracle's accuracy (xi coverage
42 %, shallow xi 1.054, false anisotropy 1.033 at 160-250 km, 60-160 km too low). The fixed-tau runs are thus
optimistic; this is the realistic case without independent absolute phase information.
