Project nomelt2g_x03_def
  run tag _nomelt2g_x03_def, sampler pt, archived 2026-12-07 20:15 from <scratch>/work11/RL_array_multimode_waveform_inv

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_nomelt/'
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

Results: figures/summary.txt (statistics), figures/posterior_summary_nomelt2g_x03_def.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_nomelt2g_x03_def_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('nomelt2g_x03_def');          % the exact options of this run
  >> opt = load_project('nomelt2g_x03_def', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters, run script and comparison script only. ---
NoMelt geometry with the NEW DEFAULTS (commit cfcbb37), 4 ensembles. Data/experiment options as
nomelt2g_x03_taudj_sx_jm (ASWMS_nomelt/, x03 step 1 with Rayleigh + Love + ambient noise, ambient-noise dispersion
in step 2, spec_K 6 / spec_Kt 5, 3 events excluded, tau sampled, dth priors 5 deg). Inversion settings all default:
update_ref 'burnin', pt_start and pt_restart 'refT1_TNjitter', smooth 'vsv_xi' [2e-4 9e-5], joint move p_joint 0.4
'both' nT 3, width cap 0.1. Run script queue_nomelt2g_x03_def.sh; comparison cmp_nm_def.m.

The end-of-burn-in reference update was REJECTED (the end-of-burn-in states fit worse with it, dL = -739 to
-2,206), so there was no restart: the sampling continued from the burn-in states (as update_ref 'lin').

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                              vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  nomelt2g_x03_taudj_sx (10)   82 %  69 %  59 %  1.51/1.72/1.73     1.029 [0.987-1.074]   1.051 [1.032-1.077]   1.060 [1.026-1.101]
  nomelt2g_x03_taudj_sx_jm(10) 77 %  68 %  64 %  1.86/1.98/1.96     1.050 [1.014-1.093]   1.049 [1.027-1.066]   1.046 [1.018-1.081]
  nomelt2g_x03_def (4)         33 %  30 %  40 %  2.79/2.23/1.86     1.080 [1.069-1.086]   1.042 [1.034-1.050]   1.025 [1.015-1.035]
Mean |err| Vsv 0.039, Vsh 0.050, xi 0.018 (sx 0.030 / 0.083 / 0.034; jm 0.027 / 0.065 / 0.024).
Per ensemble (cmp_nm_def.m; band means of the ensemble-mean profiles minus truth):
                               ens  gap to true logL   xi 7-60   xi 160-250  |xi err|   Vsv 7-60  Vsv 160-250  |Vsv err|
  nomelt2g_x03_taudj_sx         4     6158-6711        -0.049     +0.055     0.040     -0.031     +0.043      0.029
  nomelt2g_x03_taudj_sx_jm      4     5340-5703        -0.030     +0.050     0.033     -0.025     +0.019      0.018
  nomelt2g_x03_def              4     3934-5965        +0.003     +0.024     0.017     -0.023     -0.033      0.023
  (all 10: sx gap 5096-6711, xi -0.048/+0.059, 0.040; jm 4598-5781, -0.026/+0.045, 0.029)
Reading: the shallow/deep xi trade-off is largely resolved (shallow xi on the truth, deep excess halved) and two
ensembles fit better than any earlier NoMelt ensemble (gap ~3,900-4,000), but the posteriors are much narrower
(xi 5-95 width 0.021 vs 0.059-0.084), so coverage drops to 30-40 %, and the ensembles disagree (Vsv R-hat 2.8).
Deep Vsv is now too slow (-0.033). Joint move at T = 1: cov 8-10 %, hess 30-35 %; 0-3 Hessian widths capped.

--- Rerun locally (added 2026-12-08) ---
This archive also holds everything a rerun needs (~220 MB; force-added past .gitignore for this run only):
  data/ASWMS_nomelt/                 synthetic waveform data (eventmat, sacdata, winpara) and the reference
                                     branch synthetics (branchmat/RLinv_step1_s1AN_x03/), synth_truth.mat
  data/CARDS/                        model cards: pa5_5km.card (truth), RLinv_step1_s1AN_x03.card (step-1 reference)
  data/ambient_noise/ant_*.mat       the three step-2 dispersion sets (opt.s2_disp_sets)
  step1/step1_s1AN_x03.mat           step-1 result (opt.s1_file)
  step2/prep_nomelt2_x03.mat         step-2 prep (reference MINEOS tables/kernels, idagrn6 synthetics)
  parameters/opt_used.mat            the exact options
Not included: the chains (step2/chain_*.mat) and the updated-reference prep; rerunning recreates them.
From RL_array_multimode_waveform_inv/ (the code of commit f6cfbdf or later; run_MINEOS and FORTRAN/bin built):
  cp results/nomelt2g_x03_def/data/CARDS/*.card ../run_MINEOS/CARDS/
  cp results/nomelt2g_x03_def/data/ambient_noise/ant_*.mat .
  cp results/nomelt2g_x03_def/step1/step1_s1AN_x03.mat .
  >> opt = load_project('nomelt2g_x03_def', true);   % waveform data and prep file from this archive
  >> opt.project_tag = 'nomelt2g_x03_def_local';      % new name, so this archive is not overwritten
  >> D3_step2_waveform_inv                            % setup, burn-in, reference update, sampling; D4 at the end
Notes: the archived options were 4 ensembles (opt.nens), update_ref 'burnin' (the default is now 'lin_burnin';
set opt.update_ref to change), 6 temperatures, NoMelt burn-in ~5 s per iteration per ensemble (about 2.5 h for
the run on 4 cores; run ensembles in parallel with ENSEMBLES="n" as in queue_nomelt2g_x03_def.sh, BURN_ONLY=1
for the burn-ins first).
