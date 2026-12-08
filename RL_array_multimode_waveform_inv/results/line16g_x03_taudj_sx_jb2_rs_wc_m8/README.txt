Project line16g_x03_taudj_sx_jb2_rs_wc_m8
  run tag _line16g_x03_taudj_sx_jb2_rs_wc_m8, sampler pt, archived 2026-12-08 18:25 from <scratch>/work11/RL_array_multimode_waveform_inv

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_line16/'
  nbranch_data         = 16
  nm                   = 8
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
  prepfile             = 'prep_line16_x03_m8.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line16/synth_truth.mat): true model 'pa5_5km', data branches 16, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line16g_x03_taudj_sx_jb2_rs_wc_m8.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line16g_x03_taudj_sx_jb2_rs_wc_m8_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line16g_x03_taudj_sx_jb2_rs_wc_m8');          % the exact options of this run
  >> opt = load_project('line16g_x03_taudj_sx_jb2_rs_wc_m8', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters, run script, options and comparison script only. ---
Overtone-bias test, part 2: the 16-branch "true" waveforms of line16g_x03_taudj_sx_jb2_rs_wc (ASWMS_line16/), now
modeling 8 branches (nm 8; new step-2 prep prep_line16_x03_m8.mat with branches 0-7 of the x03 reference).
Everything else identical (update_ref 'burnin' + restart + joint-move width cap, 4 ensembles). Options in
P_line16_m8.txt; run script queue_line16g_x03_taudj_sx_jb2_rs_wc_m8.sh; 2.6 s per iteration (4 branches: 1.3).
- full reference update ACCEPTED (end-of-burn-in states +118 to +1,474; with 4 modeled branches it was rejected);
  restart in all 4 ensembles;
- "log L(true)" (52,404) is the true structure modeled with 8 branches against 16-branch data; the chains fit
  better (58,547-58,793), so it is not a target here.

Band errors (cmp_line16.m; ensemble-mean profile minus truth, mean of 4 ensembles):
                          7-60 km   60-160    160-250   250-350   mean |err|
  xi   4-branch data      -0.007    -0.009    +0.016    +0.001     0.009
       16 data / 4 mod    -0.029    -0.005    +0.039    +0.057     0.032
       16 data / 8 mod    -0.014    -0.017    +0.025    +0.004     0.015
  Vsv  4-branch data      -0.017    -0.003    +0.010    +0.009     0.012 km/s
       16 data / 4 mod    -0.022    +0.005    +0.016    +0.077     0.030
       16 data / 8 mod    -0.018    -0.001    +0.014    +0.025     0.015
  Vsh  4-branch data      -0.033    -0.021    +0.045    +0.010     0.027
       16 data / 4 mod    -0.088    -0.006    +0.100    +0.210     0.101
       16 data / 8 mod    -0.049    -0.036    +0.070    +0.034     0.047
Truth in 5-95 %: Vsv 73 %, Vsh 35 %, xi 43 % (16/4: 47 / 20 / 29 %; 4-branch data: 66 / 32 / 79 %).
R-hat median Vsv/Vsh/xi 1.45/1.65/1.90 (16/4: 2.11/1.97/1.99). Noise sigma / sigma_true: Love 2.19, Rayleigh
4.62 (16/4: 3.73, 4.12; 4-branch data: 3.02, 3.52); Love noise correlation 0.61.
Reading: modeling 8 branches removes most of the deep bias (250-350 km xi +0.057 -> +0.004, Vsh +0.21 -> +0.03 km/s,
Vsv +0.077 -> +0.025 km/s) and halves the overall errors; a residual bias remains at 60-250 km (xi -0.017 / +0.025)
and the coverage of xi stays low (43 %). Branches 8-15 still leak in, mostly into the Rayleigh noise (4.6 x).
