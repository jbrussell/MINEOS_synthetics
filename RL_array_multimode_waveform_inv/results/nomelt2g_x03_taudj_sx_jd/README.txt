Project nomelt2g_x03_taudj_sx_jd
  run tag _nomelt2g_x03_taudj_sx_jd, sampler pt, archived 2026-12-07 00:23 from /tmp/claude-0/-home-user-MINEOS-synthetics/578903d7-e992-5265-9feb-4720fd8705a2/scratchpad/work11/RL_array_multimode_waveform_inv

Key settings (all of them in settings.txt and parameters/opt_used.mat):
  trueid               = 'pa5_5km'
  aswms_dir            = 'ASWMS_nomelt/'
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

Results: figures/summary.txt (statistics), figures/posterior_summary_nomelt2g_x03_taudj_sx_jd.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_nomelt2g_x03_taudj_sx_jd_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('nomelt2g_x03_taudj_sx_jd');          % the exact options of this run
  >> opt = load_project('nomelt2g_x03_taudj_sx_jd', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

nomelt2g_x03_taudj_sx plus the joint tau-cycle / arrival-angle check in the burn-in ('jumpd_every' 250,
'jumpd_ngn' 2; cycle_jump_dth.m): at iterations 250, 500, 750 of the burn-in every record-branch tries
tau +- one cycle at the short or long periods combined with dth restarted at the current value, at zero
or at the fundamental branch's value, 2 Gauss-Newton steps each, best kept if log L improves. No block
moves. Everything else as nomelt2g_x03_taudj_sx.
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                              vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  nomelt2g_x03_taudj_sx        82 %  69 %  59 %  1.51/1.72/1.73     1.029 [0.987-1.074]   1.051 [1.032-1.077]   1.060 [1.026-1.101]
  nomelt2g_x03_taudj_sx_jd     71 %  57 %  50 %  1.64/1.47/1.51     1.027 [0.995-1.065]   1.052 [1.033-1.066]   1.062 [1.025-1.089]
Mean |err| Vsv 0.032, Vsh 0.084, xi 0.034 (without the check 0.030 / 0.083 / 0.034).
The check is active: at T = 1 it kept 27-48 changes per check and ensemble (of 88 record-branches;
110-125 per ensemble over the three checks; about 700 over all temperatures), slightly fewer at the
later checks. But the end result is unchanged:
- whole-cycle tau shifts: 29 of 88 record-branches, the same records and the same k on every branch
  (branch 0: 3, 1: 5, 2: 14, 3: 7) as without the check;
- Rayleigh-overtone arrival angles: constant-term rms error 1.00 / 1.02 / 1.66 deg on branches 1-3
  (without: 0.97 / 1.05 / 1.71), linear term 5.25 / 2.57 / 1.86 (4.99 / 2.62 / 1.80), truth in 5-95 %
  for 27-36 % (27-45 %);
- chain median log L 280,960-282,849 (gap to the truth 4,760-6,650; without: 280,899-282,514,
  5,100-6,700); reference update again rejected (dL -764..-11 for all 10 ensembles);
- the same xi ridge: per ensemble shallow (7-60 km) errors -0.017..-0.079 and deep (160-250 km)
  +0.025..+0.082, correlated at r = -0.87 (without: -0.93); spread across ensembles slightly smaller
  (std 0.019 / 0.015 against 0.026 / 0.020); corr(log L, mean |xi err|) = -0.23 (-0.33);
- cost: burn-in about 6.1 s per iteration against 5.1 s (+20 %).
Reading: the kept changes are local improvements (mostly dth restarts and small tau/dth adjustments
that the relinearization would also reach) that do not move any record to a different cycle in the
end, nor the structure. Together with the offline test of cycle_jump_dth (gains of +45..+153 log
units at fixed structure against a gap of about 5,000), the nuisance optima are a small part of the
log L gap; the structural (xi + Vsv) sampling is the main problem (results/
ridge_offline_nomelt2g_x03_taudj_sx). jumpd_every stays 0 by default.
