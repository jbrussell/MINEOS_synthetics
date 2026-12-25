Project nomelt2g_x03_def_lb
  run tag _nomelt2g_x03_def_lb, sampler pt, archived 2026-12-25 04:31 from <scratch>/work/RL_array_multimode_waveform_inv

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

Results: figures/summary.txt (statistics), figures/posterior_summary_nomelt2g_x03_def_lb.mat
  (pooled posterior and its statistics), figures/*.png, step2/chain_nomelt2g_x03_def_lb_XX.mat (samples).

Folders: parameters/ (parameters_RL.m of the run, opt_used.mat), figures/, step1/, step2/, data/ (waveform data and model cards)

Rerun (from RL_array_multimode_waveform_inv/):
  >> opt = load_project('nomelt2g_x03_def_lb');          % the exact options of this run
  >> opt = load_project('nomelt2g_x03_def_lb', true);    % the same, with the archived waveform data (data/)
  then, as for a new run: D1_step1_Bayesian_disp (step 1), D2_step2_prep_mineos_idagrn,
  D3_step2_waveform_inv (D4_step2_plot_results is called at the end). For synthetic data

--- Repository copy: figures (with record_sections/), summary, settings, parameters, step1 and the run script only. ---
Test 3: nomelt2g_x03_def (NoMelt geometry, current defaults, 4 ensembles; archived data and prep) rerun with
update_ref 'lin_burnin' (lin_updates 3): burn-in in 3 stages of 250, MINEOS linearization updates after stages 1
and 2, the full reference update (MINEOS + idagrn6) after stage 3, then the restart (375-iteration second burn-in).
nomelt2g_x03_def used update_ref 'burnin' (one full update at the end of burn-in), which was REJECTED (end-of-burn-in
states dL -739 to -2,206), so it never restarted. Run script queue_nomelt_lb.sh. Run in a new container with
MINEOS/idagrn6 rebuilt for Linux; D4's log L(true) at the original reference reproduces the archived run exactly
(287,610.1), so log L values are directly comparable.

- both linearization updates done; full update ACCEPTED (log L(true) 287,610 -> 288,021; end-of-burn-in states +457
  to +595); restart in all 4 ensembles.

Comparison (truth in 5-95 %; R-hat median; xi band means [5-95 %], true 1.077 / 1.064 / 1.001 / 1.001):
                    vsv   vsh   xi    R-hat vsv/vsh/xi  xi 7-60 km           60-160               160-250              250-350
  _def    (burnin)  33 %  30 %  40 %  2.79/2.23/1.86    1.080 [1.069-1.086]  1.042 [1.034-1.050]  1.025 [1.015-1.035]  1.010 [1.000-1.016]
  _def_lb (lin_b.)  74 %  69 %  57 %  1.45/2.10/2.34    1.065 [1.048-1.081]  1.045 [1.033-1.063]  1.034 [1.014-1.057]  1.003 [0.976-1.023]
Mean |err| Vsv / Vsh / xi: 0.021 / 0.045 / 0.017 (_def 0.039 / 0.050 / 0.018).
5-95 % width Vsv / Vsh / xi: 0.062 / 0.121 / 0.047 (_def 0.052 / 0.071 / 0.021).
Posterior median log L per chain: 282,348-282,682 (_def 281,645-283,676); gap to log L(true) at the run's final
reference 5,339-5,673 (_def, at the original reference, 3,934-5,965).

Time shifts and amplitudes (nuisance vs truth):
  records with tau shifted by whole cycles: 0 of 88 (_def: 28 of 88)
  tau constant rms error by branch [2.61 1.18 1.63 3.68] s (_def [5.05 7.47 7.18 8.65]); linear [2.73 1.92 2.57 3.63]
  (_def [3.9 20.0 17.4 15.6]); B rms |B| difference [0.05 0.08 0.11 0.10] (_def [0.08 0.32 0.32 0.25]), phase
  [7 6 5 5] deg (_def [11 29 20 17]).

Reading: lin_burnin fixes the failure mode of nomelt2g_x03_def. The two intermediate linearization updates let the
reference follow the chains, so the final full update is accepted and the nuisance parameters lock onto the truth
(no cycle skips, tau errors 2-5x smaller, B much closer). Vsv is much better (coverage 74 vs 33 %, |err| halved,
R-hat 1.45 vs 2.79) and Vsh coverage more than doubles. xi is the remaining problem: the ensembles still disagree
below ~160 km (fig 1: one ensemble with xi ~1.09 at 180 km, another ~0.93 at 280 km), hence xi R-hat 2.34 and the
wide 160-350 km bands; the pooled 160-250 km mean is high (1.034 vs 1.001) and 60-160 km low (1.045 vs 1.064), the
same depth trade-off as before. The gap to log L(true) (5,300-5,700) is still much larger than on the line
(700-1,400): with 22 events the chains have not found the true basin of the deep xi structure in 1,500 iterations.
