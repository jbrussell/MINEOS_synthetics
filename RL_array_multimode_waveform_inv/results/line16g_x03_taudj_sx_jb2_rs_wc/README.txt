Project line16g_x03_taudj_sx_jb2_rs_wc
  run tag _line16g_x03_taudj_sx_jb2_rs_wc, sampler pt, archived 2026-12-08 00:16 from <scratch>/work11/RL_array_multimode_waveform_inv

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_line16/'
  nbranch_data         = 16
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
  prepfile             = 'prep_line16_x03.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line16/synth_truth.mat): true model 'pa5_5km', data branches 16, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line16g_x03_taudj_sx_jb2_rs_wc.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line16g_x03_taudj_sx_jb2_rs_wc_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line16g_x03_taudj_sx_jb2_rs_wc');          % the exact options of this run
  >> opt = load_project('line16g_x03_taudj_sx_jb2_rs_wc', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters, data/run scripts and comparison script only. ---
Overtone-bias test: line2g_x03_taudj_sx_jb2_rs_wc (update_ref 'burnin' + restart + joint-move width cap, 4
ensembles) with "true" waveforms that contain 16 mode branches (0-15) instead of 4; the inversion still models
branches 0-3. Data: make_line16.sh (A0-A3 into ASWMS_line16/ with nbranch_data 16, same stations, event, noise
0.005 and seed as ASWMS_line/; step-2 prep prep_line16_x03.mat with the same x03 step-1 reference). Step 1 and the
ambient-noise dispersion sets are unchanged, so only the step-2 waveforms carry the extra overtones.
Run notes: the scratch disk filled during the sampling; ensemble 2 failed at the start of its sampling phase and
was rerun by hand from its saved burn-in (same options).
- the end-of-burn-in reference update was REJECTED (states fit worse by 222-266), so there was no restart;
- "log L(true)" (-8,929) is the true structure modelled with 4 branches against 16-branch data: not comparable.

Comparison with the identical 4-branch run (cmp_line16.m; ensemble-mean profiles minus truth, mean of 4 ensembles):
                       7-60 km   60-160    160-250   250-350   mean |err|
  xi   4 branches      -0.007    -0.009    +0.016    +0.001     0.009
       16 branches     -0.029    -0.005    +0.039    +0.057     0.032
  Vsv  4 branches      -0.017    -0.003    +0.010    +0.009     0.012 km/s
       16 branches     -0.022    +0.005    +0.016    +0.077     0.030
  Vsh  4 branches      -0.033    -0.021    +0.045    +0.010     0.027
       16 branches     -0.088    -0.006    +0.100    +0.210     0.101
Every ensemble has the deep (250-350 km) excess (xi +0.030..+0.069, Vsh +0.16..+0.23 km/s).
Summary: truth in 5-95 % Vsv 47 %, Vsh 20 %, xi 29 % (4 branches 66 / 32 / 79 %); R-hat Vsv/Vsh/xi 2.11/1.97/1.99
(1.62/1.42/1.70); xi band means 1.048 / 1.059 / 1.040 / 1.058 (true 1.077 / 1.064 / 1.001 / 1.001).
Noise: sigma / sigma_true Love 3.73, Rayleigh 4.12 (4 branches 3.02, 3.52); Love noise correlation 0.60 (0.92):
part of the overtone energy is absorbed as noise, the rest maps into the structure.
Reading: the unmodelled overtones 4-15 bias the result strongly, mostly below 160 km: deep Vsh, Vsv and xi too
high (deep xi +0.04 to +0.06, deep Vsh +0.1 to +0.2 km/s) and shallow xi too low. Modelling 4 branches is not
enough when the data contain the full overtone sum; the bias exceeds every sampling effect in the earlier tests.
