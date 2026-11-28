Project line2k
  run tag _line2k, sampler pt, archived 2026-11-28 15:41 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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
  spec_Ka              = 2  (mc)
  spec_Kt              = 3
  update_ref           = 'lin_burnin'
  lin_updates          = 3
  smooth_sig           = [0.0002 0.0002]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_line2.mat'

Synthetic data (A0, ASWMS_line/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2k.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2k_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2k');          % the exact options of this run
  >> opt = load_project('line2k', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings and parameters only (chains, prep and data files stay in the
working directory; *.mat files are not tracked). ---
Single-event line test 2k (option B): as 2j (tau free, update_ref 'lin_burnin'), reusing 2j's burn-in stages and its
accepted full reference update (files copied to the line2k tag; the copied setup file's tag/outdir were corrected),
but pt_restart 'refT1_TNjitter': after the update all PT states restart around the updated reference (the burn-in
mean; T = 1 at it, hotter ones jittered), second burn-in pt_burn2 = 375, then the same 750 sampling iterations.
logL(T=1) back to ~62k by iteration 300-400 of the restart; swap acceptance 3-24 % (2j phase 2: ~0-2 %).
Result: xi 1.054/1.054/1.038/1.005 (true 1.077/1.064/1.001/1.001; 2j 1.049/1.057/1.046/1.015). Convergence much
better: R-hat median/max xi 1.82/2.69 (2j 2.55/14.0), vsv 1.58/4.21 (2j 2.06/22.5), dispersion R-hat max <= 2.5
(2j up to 8.1); chain-mean spread halved. But the posterior is narrower (xi 5-95 width 0.042 vs 0.074) and truth
coverage fell (xi 58 %, vsh 49 %): the noise parameters went to a different state after the restart (r 0.92/0.98,
sigma/sigma_true 3.2/4.3 vs 0.87/2.5 in 2j), i.e. a smaller AR(1) innovation and a sharper likelihood. No cycle
shifts in tau. Love fundamental still in three groups (~+2.2, +2.6, +3.1 % at 15 s), now closer together; higher
Love modes tight on the truth; Rayleigh fundamental above 50 s and Rayleigh overtones split in groups.
Median logL per ensemble 62.9-63.5k, truth 64.6k (truth still above all ensembles).
