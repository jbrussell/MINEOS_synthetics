Project line2g_ant2
  run tag _line2g_ant2, sampler pt, archived 2026-12-03 13:43 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_ant2.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_ant2_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_ant2');          % the exact options of this run
  >> opt = load_project('line2g_ant2', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script (queue_line2g_ant2.sh) only. ---
As line2g_ant but the Love 5/6/7 s data with 0.2 % errors and noise (seed 1; line2g_ant 0.5 %), error scale sampled.
- reference update at the end of burn-in ACCEPTED (dL -969, +903, +699, +590).
Result: xi bands 1.039 [0.991-1.090] / 1.064 / 1.040 / 1.008 (true 1.077/1.064/1.001/1.001); coverage xi 75 %,
  vsv 84 %, vsh 69 %; R-hat xi 1.58.
- Love 5-7 s: posterior mean 0.9-1.3 % slower than the truth; error scale median 6.7 (5.5-7.9 per ensemble), i.e.
  effective errors ~1.3 %: the sampler discounts the more precise data even more. Per ensemble -2.3..+0.2 %
  (ensemble 3 fits them, scale 5.5).
Reading (with line2g_ant1): neither more precise data nor a fixed scale makes the waveform inversion fit the
short-period Love waves; the shallow structure the waveforms prefer (from the step-1 reference) is slow for Vsh
in the upper ~30 km. Next: a step-1 starting model that already fits them (D1 with opt.s1b_love, xi sampled).
