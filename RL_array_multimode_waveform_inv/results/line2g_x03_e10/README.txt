Project line2g_x03_e10
  run tag _line2g_x03_e10, sampler pt, archived 2026-12-04 01:00 from <scratch>/work11/RL_array_multimode_waveform_inv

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
  prepfile             = 'prep_line2_x03.mat'
  exclude_events       = {}

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_e10.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_e10_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_e10');          % the exact options of this run
  >> opt = load_project('line2g_x03_e10', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
line2g_x03 (step-2 reference = the x03 step-1 model, tau fixed at the truth) with 10 ensembles instead of 4.
Run script queue_line2g_x03de.sh (second part). The first attempt deadlocked: the reference update needs every
ensemble's burn-in, and 4 workers over 10 ensembles all sat waiting; now all burn-ins run first (BURN_ONLY=1).
- reference update at the end of burn-in REJECTED (dL -1749 -744 -937 -1904 -550 -611 -3691 -3373 -1384 -6278,
  mean -2122): reference kept (line2g_x03, 4 ensembles: accepted, dL +35 +1049 +697 +505). The update is the mean
  of the late burn-in samples of all ensembles, so with 10 the mean includes the poorly fitting ensembles 7, 8, 10.
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                 vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g         65 %  53 %  74 %  1.63/1.34/1.91     1.068 [1.054-1.081]   1.057 [1.047-1.068]   1.028 [1.005-1.047]
  line2g_x03     81 %  73 %  93 %  3.17/3.33/3.48     1.072 [1.064-1.083]   1.053 [1.021-1.087]   1.022 [0.999-1.038]
  line2g_x03d    86 %  69 %  81 %  1.58/1.40/1.52     1.059 [1.032-1.074]   1.057 [1.036-1.088]   1.033 [1.010-1.060]
  line2g_x03_e10 89 %  81 %  87 %  1.86/1.62/1.41     1.051 [1.016-1.083]   1.063 [1.035-1.089]   1.036 [1.013-1.055]
Vsv mean |err| 0.027 (x03 0.030), Vsh 0.054 (0.031), xi 0.017 (0.010); 5-95 % width Vsv 0.161 (0.090), Vsh 0.180
(0.101), xi 0.061 (0.043); chain-mean spread Vsv 0.040 (0.034). Median logL per ensemble 61614-63383, true 64416
(gap 1000-2800). Noise sigma/sigma_true 2.85/3.16 (x03 2.27/3.09).
Reading: 10 ensembles do not converge to one answer; they spread across separate local modes, so the pooled
posterior is wider (coverage up, widths ~1.8x) and its mean worse (shallow xi 1.051, Vsh err 0.054). R-hat is
lower than x03 mainly because the between-ensemble spread is now comparable to the (wider) pooled spread, not
because the ensembles agree. x03's good shallow xi (1.072) came with its accepted reference update, which
did not happen here (nor in x03d): the reference update is the main difference, not the ensemble count.
