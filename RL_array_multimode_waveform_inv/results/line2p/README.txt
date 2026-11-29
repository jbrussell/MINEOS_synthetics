Project line2p
  run tag _line2p, sampler pt, archived 2026-11-29 00:53 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_line150/'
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
  spec_Kt              = 4
  update_ref           = 'lin_burnin'
  lin_updates          = 3
  smooth_sig           = [0.0002 0.0002]
  smooth_hier          = false
  vsv_ref_sig          = 'step1'
  xi_ref_hier          = true
  synth_arrival_shift  = []
  noise                = 0.005
  s1_cstd              = 0.0025
  prepfile             = 'prep_line2p.mat'

Synthetic data (A0, ASWMS_line150/synth_truth.mat): true model 'pa5_5km', data branches 4, noise 0.005 x peak, seed 3, station noise spread 0

Results: figures/summary.txt (statistics), figures/posterior_summary_line2p.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2p_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2p');          % the exact options of this run
  >> opt = load_project('line2p', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script (queue_line2p.sh) only (chains,
prep and data files stay in the working directory; *.mat files are not tracked). ---
Single-event line test 2p: 2l with the Rayleigh band extended to 150 s. opt.fc = [1/112 1/100 1/20 1/17;
1/170 1/150 1/20 1/17] (Love unchanged 17-112 s; Rayleigh 17-170 s, full weight 20-150 s); new data and windows
(A0-A3, ASWMS_line150/), new prep (D2, Tdisp 12 nodes 16-173 s). Otherwise as 2l (tau free, update_ref
'lin_burnin', pt_restart 'refT1_TNjitter' + pt_restart_noise, pt_burn2 375), BUT spec_K 6 and spec_Kt 4:
with the default 4 and 3 over the wider grid even the true structure fits badly (chi^2 Love 14.5, Rayleigh 481;
the quadratic tau(w) cannot follow the true delays over 17-170 s); 6 and 4 give 1.08 / 1.52 (2l band with 4 and 3:
1.13 / 1.47). So 2p changes the band, K and Kt together.
Full update accepted: log L(true) 81141.1 -> 83719.9; end-of-burn-in logL change [412 659 367 683].
Median logL per ensemble 82.2-83.5k vs truth 83720 (all below the truth; ensemble 1 by 1.5k).
Result vs 2l:
  xi bands 1.050/1.057/1.034/1.012 (2l 1.047/1.065/1.037/1.004; true 1.077/1.064/1.001/1.001)
  coverage xi 81 % (2l 63), vsv 84 % (63), vsh 62 % (42); 5-95 widths about twice 2l's (xi 0.077 vs 0.036)
  R-hat median/max: xi 1.37/1.92 (2l 1.58/3.57), vsv 1.55/2.71 (1.50/2.30), vsh 1.55/2.46 (1.78/4.09)
  noise sigma/sigma_true 1.38 (L) 1.59 (R) (2l 1.62/1.76), r 0.71/0.77
  no whole-cycle tau shifts in any branch (2l: none either)
  Rayleigh fundamental: good to 40 s; 50-150 s broad: one ridge follows the truth (rising to +0.2 % at 150 s),
    the densest band stays slow (-0.2 to -0.3 % at 100-150 s), plus a weak fast tail; mean -0.07 % at 150 s vs
    truth +0.2 %. Better than 2l/2o at 100 s but not resolved.
  Love fundamental: one band, still fast at 16-30 s (+2.8 vs +2.0 % at 16 s), right from 50 s on.
  Rayleigh overtones 1-3 at 80-150 s now close to the truth; still several groups at 20-60 s.
Reading: the wider Rayleigh band (with the larger nuisance bases) gives the best-calibrated run of the line
tests so far: wider posteriors that contain the truth, better R-hat, no cycle shifts. The long-period Rayleigh
fundamental is better constrained but still multimodal. To separate the band from K/Kt: rerun 2l with spec_K 6,
spec_Kt 4.
