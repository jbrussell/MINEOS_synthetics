Project line2g_x03_taudj
  run tag _line2g_x03_taudj, sampler pt, archived 2026-12-04 15:58 from <scratch>/work11/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_line2g_x03_taudj.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_line2g_x03_taudj_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('line2g_x03_taudj');          % the exact options of this run
  >> opt = load_project('line2g_x03_taudj', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data
  made anew, A0_synth_make_sac_data, A1_sac2eventmat, A2_cleanup_events, A3_run_autowinpick first.
  To change a setting, edit opt (e.g. opt.spec_K = 12) and give the run a new opt.project_tag.

--- Repository copy: figures, summary, settings, parameters and the run script only. ---
line2g_x03_tau (tau sampled, x03 step-1 reference) + the step-1 ambient-noise dispersion sets of line2g_x03d
(ant_*.mat) + 10 ensembles + PT start 'refT1_TNjitter' (T = 1 at the reference, hotter temperatures at the reference
with control points jittered by N(0, [0.05 km/s, 0.02])). Run script queue_line2g_x03_taudj.sh (all burn-ins first).
- reference update at the end of burn-in ACCEPTED: dL +839 +752 +423 +891 +618 +753 +632 +681 +736 +435 (mean +676),
  all ten positive; log L(true) 64110 -> 66271. Median logL per ensemble 64364-65038 (1200-1900 below the truth).
Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001):
                    vsv   vsh   xi    R-hat vsv/vsh/xi   xi 7-60 km            60-160                160-250
  line2g_x03        81 %  73 %  93 %  3.17/3.33/3.48     1.072 [1.064-1.083]   1.053 [1.021-1.087]   1.022 [0.999-1.038]
  line2g_x03d       86 %  69 %  81 %  1.58/1.40/1.52     1.059 [1.032-1.074]   1.057 [1.036-1.088]   1.033 [1.010-1.060]
  line2g_x03_e10    89 %  81 %  87 %  1.86/1.62/1.41     1.051 [1.016-1.083]   1.063 [1.035-1.089]   1.036 [1.013-1.055]
  line2g_x03_tau    83 %  77 %  42 %  1.82/2.34/1.93     1.054 [1.010-1.087]   1.047 [1.031-1.062]   1.033 [1.011-1.066]
  line2g_x03_taudj  77 %  44 %  43 %  1.58/1.58/1.62     1.044 [1.009-1.069]   1.055 [1.039-1.077]   1.039 [1.024-1.067]
Vsv mean |err| 0.027, Vsh 0.065, xi 0.024; chain-mean spread Vsv 0.017 (lowest of all runs; tau 0.029, e10 0.040);
5-95 % width Vsv 0.073, Vsh 0.125, xi 0.048.
Dispersion sets (posterior mean - true; error scale): Love 5-7 s -0.18..-0.41 % (1.52), Rayleigh b1 5-10 s
-0.17..-0.01 % (1.31), Rayleigh b0 13-20 s -0.06..+0.04 % (1.53). Fundamental Love 20-30 s ~0.5 % fast.
Tau: whole-cycle shifts in 2 of 8 records (branch 0, k = -1, +1; line2g_x03_tau: 4 of 8); rms tau error after removing
them 0.5-2.5 s for branches 1-3 constant terms (line2g_x03_tau 7.5-10.8 s), 13.6 s for branch 0.
Reading: the start at the reference with jittered hot chains keeps the ensembles together (lowest chain-mean
spread, single bands in most dispersion panels) and gives an accepted reference update with tau sampled, and tau is
recovered much better. But the ensembles agree on a biased answer: Love fundamental too slow at 5-7 s and too fast
at 20-30 s, i.e. shallow Vsh too slow and Vsh at ~20-60 km too fast; shallow xi 1.044 (true 1.077), false
anisotropy 1.039 at 160-250 km, Vsh and xi coverage 44 / 43 %. The bias is in the joint fit, not the sampler spread.
