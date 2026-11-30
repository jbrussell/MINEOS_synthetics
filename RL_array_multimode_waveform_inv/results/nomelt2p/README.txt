Project nomelt2p
  run tag _nomelt2p, sampler pt, archived 2026-11-30 13:13 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_nomelt150/'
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
  prepfile             = 'prep_nomelt2p.mat'
  exclude_events       = {'201210091232A', '201204210116A', '201203140908A'}

Synthetic data (A0, ASWMS_nomelt150/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_nomelt2p.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_nomelt2p_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('nomelt2p');          % the exact options of this run
  >> opt = load_project('nomelt2p', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script (queue_nomelt2lp.sh) only (chains,
prep and data files stay in the working directory; *.mat files are not tracked). ---
NoMelt-geometry run of the line-2p setup: default NoMelt array and catalogue, Love 17-112 s, Rayleigh 17-170 s
(full weight 20-150 s), 12 dispersion nodes 16-173 s, arrival-angle priors at the defaults (dth_prior 5,
dth1_prior 5 deg). Same changes from the line test as nomelt2l: spec_K 6 / spec_Kt 5 (line2p: 6/4) and three
near-nodal events excluded (see results/nomelt2l/README.txt). 11 events, 22 records, 87 523 samples.
The run was stopped three times by container shutdowns (idle session) and resumed from its checkpoints
(ckpt_every 25); the chains are continuous.
Full reference update REJECTED (the states fit worse); step-1 waveform reference kept with the burn-in
linearization updates; no PT restart.
Result (truth log L 360 884.0; median log L per ensemble 355 870 / 354 982 / 355 625 / 356 054):
  xi bands 0.988 [0.941-1.028] / 1.072 / 1.061 / 1.015 (true 1.077/1.064/1.001/1.001;
    nomelt2l 1.003/1.077/1.062/0.999; line2p 1.050/1.057/1.034/1.012; line2l 1.047/1.065/1.037/1.004)
  coverage xi 47 % (nomelt2l 65, line2p 81), vsv 77 % (87, 84), vsh 55 % (60, 62)
  5-95 widths xi 0.073 (nomelt2l 0.111, line2p 0.077)
  R-hat median/max xi 1.32/10.1 (nomelt2l 1.40/2.18, line2p 1.37/1.92)
  noise sigma/sigma_true 2.97 (L) 3.68 (R) (nomelt2l 2.75/2.94, line2p 1.38/1.59); noise r 0.93 (L), 0.98 (R,
    at rhomax) vs empirical 0.67/0.70
  whole-cycle tau shifts on 1/2/1/0 of 22 records; fundamental tau rms z 17-60 (narrow and offset)
Per ensemble (xi 7-60 / 60-160 / 160-250 km; noise sigma ratio L, R; fundamental phase-velocity error):
  1: 1.012 / 1.048 / 1.067; 2.9, 3.9; Love within 0.3 %; Rayleigh right to 60 s, -0.3 to -0.8 % at 90-170 s
  2: 0.943 / 1.122 / 1.075; 3.0, 3.7; Love +0.8 % at 25-170 s; Rayleigh -0.4 to -1.3 % at 70-170 s
  3: 1.002 / 1.054 / 1.055; 3.9, 3.8; Love within 0.25 %; Rayleigh -0.3 to -0.6 % at 110-170 s
  4: 0.993 / 1.066 / 1.047; 2.4, 3.8; Love within 0.2 % (-0.5 % at 16 s); Rayleigh within 0.4 %
Reading: as nomelt2l, every ensemble stays 4 800-5 900 below the truth and puts the misfit in the noise model
(Rayleigh r at rhomax in all four, sigma 3.7-3.9x true). The wider Rayleigh band that helped the line test does
not help here. Shallow xi is near 1 even where the Love fundamental is right to 0.2 %, so the shallow error is
taken up by Vsv and the per-record nuisance (tau narrow and offset, rms z up to 60), not by the fundamental
dispersion. The slow long-period Rayleigh fundamental again goes with xi 1.05-1.07 at 160-250 km.
Open: whether the default arrival-angle priors or the multi-event geometry causes the gap to the truth
(a NoMelt run with dth priors 0.01, or chains started at the true structure, would separate them).
