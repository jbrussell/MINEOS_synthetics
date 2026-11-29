Project nomelt2l
  run tag _nomelt2l, sampler pt, archived 2026-11-29 18:15 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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
  update_ref           = 'lin_burnin'
  lin_updates          = 3
  smooth_sig           = [0.0002 0.0002]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_nomelt2l.mat'
  exclude_events       = {'201210091232A', '201204210116A', '201203140908A'}

Synthetic data (A0, ASWMS_nomelt/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_nomelt2l.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_nomelt2l_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('nomelt2l');          % the exact options of this run
  >> opt = load_project('nomelt2l', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script (queue_nomelt2lp.sh) only (chains,
prep and data files stay in the working directory; *.mat files are not tracked). ---
NoMelt-geometry run of the line-2l setup: the default NoMelt array (stations_nomelt.txt, 16 stations) and catalogue
(events_nomelt_2012.cmt), band 17-112 s for both wave types, arrival-angle priors back at the defaults
(dth_prior 5, dth1_prior 5 deg; the line tests used 0.01).
Differences from line2l besides the geometry:
  - spec_K 6, spec_Kt 5 (line2l: 4/3). With K4/Kt3 the Rayleigh records of the 7600-9500 km events did not fit
    even at the true structure (chi2 107-4140); K6/Kt5 brings all records to chi2 0.83-1.6. Kt 5 needed the
    Legendre bases generalised to any order (spec_basis, spec_refine).
  - exclude_events: 201210091232A, 201204210116A, 201203140908A (Rayleigh, and for the last also Love, radiation
    toward the array near a node: R0 amplitude 0.25, 0.11, 0.28 of the azimuthal maximum). 201207282004A is
    dropped by A2. 11 events, 22 records, 69 711 samples.
Full reference update REJECTED (end-of-burn-in logL change [-1261 -1619 -1113 -990]): the step-1 waveform reference
was kept with the burn-in linearization updates; no PT restart.
Result (truth log L 286 818.7; median log L per ensemble 280 414 / 280 061 / 280 992 / 284 092):
  xi bands 1.003 [0.860-1.108] / 1.077 / 1.062 / 0.999 (true 1.077/1.064/1.001/1.001;
    line2l 1.047/1.065/1.037/1.004; line2p 1.050/1.057/1.034/1.012)
  coverage xi 65 % (2l 63, 2p 81), vsv 87 % (63, 84), vsh 60 % (42, 62)
  5-95 widths xi 0.111 (2l 0.036, 2p 0.077), vsv 0.164, vsh 0.271
  R-hat median/max xi 1.40/2.18 (2l 1.58/3.57, 2p 1.37/1.92)
  noise sigma/sigma_true 2.75 (L) 2.94 (R) (2l 1.62/1.76, 2p 1.38/1.59); noise r 0.88/0.90 vs empirical 0.67/0.68
  whole-cycle tau shifts on 3/3/4/1 of 22 records (branches 0-3)
Per ensemble (xi 7-60 / 60-160 / 160-250 km; noise sigma ratio L, R; fundamental-mode phase-velocity error):
  1: 0.994 / 1.078 / 1.071; 2.6, 2.5; Love -0.2 %, Rayleigh -0.5 to -1.0 % at 60-115 s
  2: 0.956 / 1.074 / 1.061; 3.5, 2.2; Love -0.6 to -1.5 %, Rayleigh -0.4 to -0.5 % at 60-115 s
  3: 1.052 / 1.096 / 1.050; 4.0, 3.4; Love +0.5 to +2.2 %, Rayleigh -0.6 to -0.85 % at 60-115 s
  4: 1.010 / 1.059 / 1.065; 1.1, 3.9; Love within 0.3 %, Rayleigh within 0.3 % (Rayleigh misfit in the overtones)
Reading: no ensemble reaches the truth (best 2 700 below). Each fits at most one wave type: ensemble 4 fits Love
(sigma ratio 1.1) but not Rayleigh; ensembles 1-3 fit neither well and absorb the misfit in the noise model (r at
or near rhomax 0.98, sigma 2.5-4x true). The slow long-period Rayleigh fundamental of ensembles 1-3 is what puts
xi at 160-250 km at 1.05-1.07. Shallow xi again follows each ensemble's Love-fundamental error. Multi-event
geometry with free arrival angles (default priors) and per-record tau leaves many more local modes than the
single-event line, and the PT temperatures (Tmax 20, swap 0-9 %) do not connect them.
Plotting fix: fig4/fig12 now pick events that have records (the 8th event index was excluded here; D4 stopped).
