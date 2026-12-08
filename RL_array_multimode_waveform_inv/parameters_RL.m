% PARAMETERS_RL  Settings for the two-step inversion. Called by every
% driver (D1_..., D2_..., D3_..., D4_...). Edit the values here, or define
% a struct OPT with any of these fields before running a driver.
%
% Step 1 (D1): fundamental-mode Rayleigh phase velocities (MINEOS, 20-100 s)
%   -> isotropic Vsv model (xi = 1), linearized inversion as in
%   ../run_MINEOS/c2_RLphv_inv_vsvh_vpvh_rho_eta.m. True model PA5, starting
%   model an isotropic PA5 without its lid/LVZ (Vs linear in depth from the
%   Moho to 250 km) with the Vp/Vs, rho/Vs, eta and Q of PA5
%   (opt.s1_start_model = 'pa5_iso').
% Step 2 (D2-D4): multimode Love + Rayleigh array waveform inversion
%   (rjMcMC) for Vsv, Vsh and xi, with the step-1 model as the reference.
%   Data: idagrn6 seismograms of PA5 with branches 0..nbranch_data-1;
%   modeled: branches 0..nm-1.
% In both steps Vpv, Vph and density follow Vsv and Vsh with the
% Vpv/Vsv, Vph/Vsh and rho/Vsv ratios of the starting/reference model.

if ~exist('opt', 'var'), opt = struct(); end
here_ = fileparts(mfilename('fullpath'));
addpath(fullfile(here_, 'functions'));
addpath(fullfile(here_, 'functions', 'aswms'));                 % ASWMS-Q functions (A1-A3)
addpath(fullfile(here_, 'functions', 'octave_shims'), '-end');  % only where a toolbox lacks them
mdir_ = fullfile(here_, '..', 'run_MINEOS');
addpath(fullfile(mdir_, 'functions'));
opt = opt_defaults(opt, struct( ...
    ... % ---- project: name and archive of a run ----
    'project_tag', '', ...               % NAME OF THE PROJECT (run): when set, the run tag is '_<project_tag>'
    ...                                  %   (setup_<project_tag>.mat, chain_<project_tag>_XX.mat,
    ...                                  %   figs_<project_tag>/) and D4 archives the run in
    ...                                  %   <results_root>/<project_tag>/ (save_project_results.m: figures,
    ...                                  %   summaries, mat files, waveform data, this file and the exact
    ...                                  %   options; rerun with opt = load_project('<project_tag>')).
    ...                                  %   '' = from the run tag (opt.tag, default '_<sampler>') without the '_'
    'results_root', 'results', ...       % folder of the project archives
    'save_results', true, ...            % archive the run at the end of D4
    'results_data', true, ...            % also archive the waveform data (opt.aswms_dir), the reference prep
    ...                                  %   file and the model cards (~50-150 MB per project)
    ... % ---- models and files ----
    'mdir',      mdir_, ...              % run_MINEOS (MINEOS cards, drivers, ../FORTRAN/bin)
    'trueid',    'pa5_5km', ...          % true model (CARDS/<trueid>.card)
    'zmoho',     12, ...                 % Moho of the true model (km below sea level)
    'eventfile', fullfile(here_, 'events_nomelt_2012.cmt'), ...
    'stationfile', fullfile(here_, 'stations_nomelt.txt'), ...
    'exclude_events', {{}}, ...          % event ids (cell) left out of step 2 (D3), e.g. events whose Rayleigh
    ...                                  %   or Love radiation toward the array is near a node
    ... % ---- synthetic station circle (A00_make_station_circle.m) ----
    'circle_N',           16, ...        % number of stations, evenly spaced in azimuth
    'circle_aperture_km', 1000, ...      % diameter of the circle (km)
    'circle_fill',        true, ...      % also stations inside the circle (centre + concentric rings)
    'circle_dense_power', 1.75, ...      % rings at r*(j/m)^p: p > 1 denser towards the centre, 1 = evenly spaced
    'circle_file',        '', ...        % station file to write ('' = stations_circle_<aperture>km_N<N>[_fill].txt)
    'circle_ref',  fullfile(here_, 'stations_nomelt.txt'), ...   % centre (mean position) and elevation of this array
    ... % ---- synthetic station line along one event's great circle (A00b_make_station_line.m) ----
    'line_event',      '201210280304A', ... % event (id in opt.eventfile); also writes events_<id>.cmt
    'line_length_km',  2000, ...         % length of the line (km), centred on the array centre
    'line_spacing_km', 50, ...           % station spacing (km)
    'line_file',       '', ...           % station file to write ('' = stations_line_<event>_<length>km.txt)
    'line_ref',    fullfile(here_, 'stations_nomelt.txt'), ...   % centre (mean position) and elevation of this array
    ... % ---- step 1: isotropic Rayleigh inversion (D1) ----
    's1_periods',   logspace(log10(20), log10(150), 24), ...   % (s) step-1 dispersion periods (24, log-spaced, 20-150 s)
    's1_cstd',      0.0025, ...          % data uncertainty (fraction of c); also the std of the synthetic noise
    's1b_noise',    true, ...            % synthetic step-1 dispersion data: add Gaussian noise of std s1_cstd*c
    's1b_noise_seed', 1, ...             %   (D1 linearized and D1_step1_Bayesian_disp.m; seed of the noise)
    's1b_love',     [], ...              % D1_step1_Bayesian_disp.m: fundamental-mode Love phase velocities too (e.g. ambient
    ...                                  %   noise at 5-7 s), and xi sampled with the step-2 xi prior (xi_ref_*): struct with
    ...                                  %   periods, cstd (fraction), noise, seed (synthetic) or file; [] = off (Vsv only)
    's1b_kxmax',    15, ...              %   ... interior xi control points (s1b_love)
    's1b_rayleigh_an', [], ...           % D1_step1_Bayesian_disp.m: ambient-noise Rayleigh sets (struct array: name, branch,
    ...                                  %   periods, cstd, noise, seed, file, range), e.g. the first overtone (branch 1) at 5-10 s
    ...                                  %   and the fundamental mode at 13-20 s; each with its own error multiplier
    's1_start_model', 'pa5_iso', ...     % starting model of step 1: 'pa5_iso' = isotropic PA5 without lid/LVZ
    ...                                  %   (Vs linear in depth from the Moho to s1_zlin km, PA5 Vp/Vs, rho/Vs,
    ...                                  %   eta and Q; functions/pa5_iso_ref_card.m; the only starting model)
    's1_zlin',      250, ...             % (km below sea level) 'pa5_iso': PA5 below this depth
    's1_start',     '', ...              % starting card (written to CARDS; '' = RLinv_pa5iso)
    's1_work',      'RLinv_s1_work', ... % card used for the MINEOS recalculations
    's1_final',     'RLinv_step1', ...   % step-1 model (written to CARDS): the step-2 reference
    's1_file',      'step1_result.mat', ...
    's1_eps',       struct('data', 1, 'H', 0.02, 'J', 0.001, 'F', 2, 'vpvs', 10, ...
                           'rhovs', 10, 'xi', 100, 'eta', 10), ...
    's1_z_dampbot', 300, 's1_zmax', 400, ...   % (km below sea level)
    's1_nit',       4, ...               % iterations (MINEOS recalculated after each)
    ... % ---- waveform period band (A0, A3, A4, D2, D3) ----
    'fc', [1/112 1/100 1/20 1/17], ...   % band-pass corners [f1 f2 f3 f4] (Hz) of the waveforms: cosine taper
    ...                                  %   f1-f2 and f3-f4, full weight f2-f3 (default 17-112 s, full 20-100 s);
    ...                                  %   or two rows [Love; Rayleigh] for separate bands, e.g.
    ...                                  %   [1/112 1/100 1/25 1/20; 1/112 1/100 1/20 1/17] (wave_band.m).
    ...                                  %   Used by A0 (noise), A3 (window picking), A4, D2 (record sections,
    ...                                  %   dispersion nodes Tdisp = 0.95/f4 .. 1.02/f1 of both bands unless
    ...                                  %   opt.Tdisp is set)
    ...                                  %   and D3 (the frequencies fitted). A new band needs a new prep file
    ...                                  %   (D2) and new windows (A3); maxF must exceed f4 (mHz)
    ... % ---- data: ASWMS-Q event files (A0 synthetic only; A1-A3 for synthetic and real data) ----
    'data_source',  'aswms', ...         % 'aswms': the data are read from the ASWMS-Q event files
    ...                                  %   <aswms_dir>eventmat/<event id>_<component>.mat (A1-A3; for the
    ...                                  %   synthetic test written from the SAC files of A0); 'internal': the
    ...                                  %   previous behaviour (true-model synthetics computed in step 2, noise
    ...                                  %   added to the processed records)
    'aswms_dir',    ['ASWMS' filesep], ... % ASWMS-Q working directory (sacdata/, eventmat/, winpara/, branchmat/)
    'aswms_components', {{'BHT', 'BHZ'}}, ... % channel names of the [Love Rayleigh] records (SAC KCMPNM)
    'aswms_net',    'XX', ...            % network code of the synthetic SAC files
    'aswms',        struct(), ...        % overrides of the ASWMS-Q parameters (aswms_parameters.m), e.g.
    ...                                  %   struct('snr_tol', 3, 'maxdepth', 50, 'min_sta_num', 5)
    'synth_len_hr', 2, ...               % A0: length of the synthetic SAC records (h; ASWMS-Q needs dist/2 km/s)
    'synth_seed',   3, ...               % A0: random seed of the noise
    'truthfile',    'synth_truth.mat', ... % A0: noise-free records, noise and true model (in aswms_dir)
    'noise_guess',  0.03, ...            % real data without noise levels: starting noise level (fraction of peak)
    'noise_levels', 'pre', ...           % 'pre': noise std of each record and station measured before the first
    ...                                  %   arrival (dist/13.5 km/s - 60 s after the origin, plus any samples
    ...                                  %   before the origin); the sampled sigma is a scale factor on it;
    ...                                  %   'none': one sigma per wave type
    ... % -- noise model: how the correlation between neighbouring noise samples enters the likelihood --
    ...   %   noise_model picks ONE model; the three settings below it apply only to some models
    ...   %   (marked [used by: ...]) and are IGNORED otherwise (with the default 'ar1': all three).
    'noise_model',  'ar1', ...           % 'ar1'  (DEFAULT) AR(1): sample i correlates with sample i-1 through r;
    ...                                  %        r and sigma are SAMPLED in the inversion (the "r = [...]" in the logs)
    ...                                  % 'fdom' frequency-domain likelihood: the in-band spectrum of each station's
    ...                                  %        window weighted by its noise spectrum from the pre-P noise
    ...                                  %        (fdom_operator.m); meant for real data. FIXED (r not sampled)
    ...                                  % EXPERIMENTAL, AR models FITTED ONCE to the pre-P noise and then FIXED:
    ...                                  % 'ar2'  AR(2), one per wave type, pooled over stations
    ...                                  % 'arp'  AR(p), p = noise_arp, one per wave type, pooled over stations
    ...                                  % 'emp'  AR(p), p = noise_arp, one per station of each record
    ...                                  %   (test with band-passed noise, 4 s sampling: none of the fixed AR models
    ...                                  %   whitens it better than AR(1) - residual lag-1 correlation 0.6-0.65 vs
    ...                                  %   0.56 - because the band is ~1/3 of the Nyquist range, so the noise
    ...                                  %   covariance is nearly singular; high orders are unstable)
    'noise_psd',    'shape', ...         % [used by: 'fdom'] noise spectra: 'shape' = one spectral shape pooled over
    ...                                  %   stations x each station's level; 'station' = each station's own spectrum
    'noise_arp',    8, ...               % [used by: 'arp', 'emp'] AR order p: each noise sample predicted from the
    ...                                  %   p samples before it ('ar2' always uses p = 2)
    'noise_nugget', 0.05, ...            % [used by: 'ar2', 'arp', 'emp'] white-noise fraction added to the pre-P
    ...                                  %   noise autocorrelation before the AR fit (keeps the fit stable)
    'synth_pre_s',  0, ...               % A0: noise before the origin (s; 0: records start at the origin)
    'synth_noise_spread', 0, ...         % A0: noise level per station x 10^(spread*U[-1,1]) (0: all equal)
    'synth_arrival_shift', [], ...       % A0: arrival-angle anomalies: sources moved along the small circle about the
    ...                                  %   array centre by +-U[min max] deg (e.g. [2 5]); [] = none (truth.dth_true)
    ... % ---- step 2: MINEOS + idagrn6 (D2) ----
    'prepfile',     'prep_step2.mat', ...
    'refid',        'RLinv_step1', ...   % reference card of step 2 (= s1_final)
    'ref_card_id',  '', ...              % '' (default): the step-1 model (s1_file) is the step-2 reference; or the
    ...                                  %   id of an existing card in CARDS used as the reference as it is
    ...                                  %   (oracle test: opt.trueid, e.g. 'pa5_5km'; D2)
    'ref_qmod',     '', ...              % Q (.qmod) of the step-1 and step-2 cards ('' = trueid)
    'nbranch_data', 4, ...               % branches 0..3 in the PA5 data (synthetic test)
    'nm',           4, ...               % branches 0..3 modeled
    'maxF',         70, ...              % mode tables up to (mHz)
    'dt',           4, 'len_hr', 1.25, ...
    'start_synth',  1, ...               % idagrn6 seismograms of the step-1 starting model (all branches)
    ...                                  %   for the D2 record sections and the waveform figures (fig4)
    ... % ---- step 2: inversion (D3) ----
    'sampler',  'pt', ...                % 'pt' (parallel tempering; default) or 'plain' (independent rjMcMC chains)
    'nuisance', 'marginal', ...          % tau_n(w), dth_n(w), B_n(w): 'marginal' (integrated out,
    ...                                  %   linearized) or 'sample' (tau, dth sampled; needs sampler 'plain')
    'relin',    1, ...                   % relinearize tau, dth and B every relin iterations (1: per proposal)
    'nuis_start', 'best', ...            % start of the nuisance fit (spec_refine), against cycle skipping of
    ...                                  %   tau_n(w): 'best' = for every record the best of 'direct' (whole band
    ...                                  %   at once: constant tau, then all terms), 'continuation_global' and
    ...                                  %   'continuation_banded' (frequency continuation, long to short periods,
    ...                                  %   with a tau basis over the whole band or over each stage's band)
    'fcont_stages', 4, ...               % stages of the frequency continuation
    'fix_tau', false, ...                % synthetic test only: tau_n(w) held at the true path delays, exactly at
    ...                                  %   every frequency (apply_fixed_tau.m; refix_tau.m after an update_ref 'burnin')
    'fix_nuisance', false, ...           % synthetic test only: B, tau, dth held at 1, 0, 0 (true values when the
    ...                                  %   reference is the true model and data = modelled branches)
    'ckpt_every', 100, ...               % checkpoint every this many iterations (resume after an interruption)
    'jump_every', 100, ...               % every this many burn-in iterations, try moving each tau_n(w) by one
    ...                                  %   cycle at the short periods and keep it if log L improves (0 = off)
    'jumpd_every', 0, ...                % every this many burn-in iterations, the joint tau-cycle / arrival-angle check
    ...                                  %   (cycle_jump_dth.m): per record and branch, tau_n +- one cycle at the short or long
    ...                                  %   periods (or unchanged) combined with dth_n restarted at its current value, at the
    ...                                  %   fundamental branch's value or at zero, jumpd_ngn Gauss-Newton steps each, the best
    ...                                  %   kept if log L improves (0 = off; cost ~ 14 x (jumpd_ngn+1) likelihoods per branch)
    'jumpd_ngn', 2, ...                  % Gauss-Newton steps per candidate of that check
    'eta_free', false, ...               % eta: false = held at the reference model; true = a free
    ...                                  %   B-spline profile (prior U[etamin, etamax], default 0.80-1.05)
    'update_ref', 'lin_burnin', ...      % 'lin': only the MINEOS linearization of the dispersion is
    ...                                  %   updated, lin_updates times during the burn-in (waveform reference of
    ...                                  %   step 1 kept, so tau, dth, B keep their meaning); 'burnin': recompute
    ...                                  %   the whole reference (MINEOS + idagrn6) once at the end of burn-in
    ...                                  %   from the mean model of all chains; 'none': keep step 1
    ...                                  %   'lin_burnin' (default): lin_updates-1 linearization updates, then the full
    ...                                  %   'burnin' update after the last burn-in stage (kept as 'lin' if rejected;
    ...                                  %   line tests: R-hat xi 1.36 vs 1.70 with 'burnin', better fits)
    'pt_restart', 'refT1_TNjitter', ...  % after an ACCEPTED full reference update ('burnin', 'lin_burnin'): '' keeps
    ...                                  %   the burn-in states; 'refT1_TNjitter' / 'ref' / 'refT1_TNrandom' restarts
    ...                                  %   the PT states around the updated reference (the burn-in mean, as
    ...                                  %   pt_start) with a second burn-in of pt_burn2 iterations (default
    ...                                  %   'refT1_TNjitter': line tests, R-hat xi 2.1 -> 1.2-1.7)
    'pt_restart_noise', false, ...       % restart: true = keep each temperature's burn-in noise sigma, rho
    'pt_burn2', [], ...                  % second burn-in after a restart ([] = pt_burn/2)
    'pt_restart_joint', 'carry', ...     % restart with the joint move (p_joint > 0): 'carry' = start the second burn-in
    ...                                  %   from the move learned in the first and keep learning it (cov window, Hessian
    ...                                  %   directions, steps) through the second burn-in; 'fresh' = learn it anew
    'fcont_burn', [], ...                % frequency continuation of the burn-in: low-pass period (s) of each burn-in
    ...                                  %   stage (update_ref 'lin'/'lin_burnin', one per lin_updates stage), last 0 =
    ...                                  %   full band, e.g. [40 25 0]; [] = off (full band throughout)
    'lin_updates', 3, ...                % 'lin' / 'lin_burnin': number of burn-in stages (linearization updates), evenly spaced
    ...                                  %   (tests: with 3 the states' dispersion change at the last one is ~0.01-0.1 % rms)
    'upd_frac', 0.2, ...                 % fraction of the burn-in (its end) averaged for the update
    'upd_ngn',  10, ...                  % Gauss-Newton steps per state to move tau, dth, B to the new reference
    'ref_prep', '', ...                  % optional prep file of another starting reference (D6)
    'spec_K',   4, ...                   % B_n(w): hat functions in log w (3 leaves a modelling error in the
    ...                                  %   Rayleigh waveforms that biases the structure; more B parameters
    ...                                  %   fit better but trade off with the structure: 12 gave multimodal,
    ...                                  %   unmixed posteriors)
    'spec_Kt',  3, 'tau_prior', 15, 'dtau_prior', 10, ...   % tau_n(w): Legendre terms, prior std (s)
    'spec_Ka',  2, ...                   % dth_n(w): Legendre terms in log w (1: constant angle per branch; 2: constant
    ...                                  %   + linear trend; 0, i.e. no arrival-angle terms, is untested)
    'dth_prior', 5, 'dth1_prior', 5, ... % dth_n(w): prior std (deg) of the constant and the higher Legendre terms
    ...                                  %   (tiny values, e.g. 0.01, hold the arrival angles at 0: line tests)
    ... % waveform windows: opt.windows chooses how; fund_margin and U_start only apply to some choices
    'windows',  'auto', ...              % how the time window of each record is set:
    ...                                  %   'auto' (default): picked from the data per event by ASWMS-Q
    ...                                  %     (A3_run_autowinpick.m, event.winpara of the event files; picker
    ...                                  %     options through 'aswms', e.g. struct('cycle_before', 2, 'cycle_after', 5));
    ...                                  %     fund_margin and U_start are NOT used
    ...                                  %   'fund': fundamental-mode window only, Delta/(U_max + fund_margin) to
    ...                                  %     Delta/U_min + 60 s, U_max/U_min = max/min fundamental-mode group
    ...                                  %     velocity of the reference over the band (cuts the faster overtones,
    ...                                  %     incl. the unmodelled branches >= nm)
    ...                                  %   'single': one window per wave type, overtones + fundamental mode,
    ...                                  %     from Delta/U_start to Delta/U_min + 60 s (one noise level)
    ...                                  %   'split': as 'single', split into an overtone and a fundamental-mode
    ...                                  %     window (a noise level each)
    'fund_margin', [0.4 0.2], ...        % [used by: windows = 'fund'] start margin (km/s, [Love Rayleigh]) added
    ...                                  %   to U_max: larger = the window opens earlier (more overtone energy),
    ...                                  %   smaller = tighter, risks cutting the front of the fundamental mode
    'U_start',  [], ...                  % [used by: windows = 'single', 'split'] window start group velocity
    ...                                  %   (km/s; scalar or [Love Rayleigh]); [] = max U of branches 1..nm-1
    ...                                  %   of the reference + 0.6 km/s
    'smooth_sig', [2e-4 9e-5], ...       % smoothness prior [sig_1 sig_2] on the curvature of the two
    ...                                  %   smooth_param profiles: log p = -1/2 sum_c int (X_c''/sig_c)^2 dz/smooth_len.
    ...                                  %   sig is the STD of the allowed curvature, not a weight:
    ...                                  %     LARGER sig = WEAKER prior = LESS smoothing (rougher profiles allowed);
    ...                                  %     SMALLER sig = STRONGER prior = MORE smoothing (penalty scales as 1/sig^2,
    ...                                  %     so halving sig quadruples it); 0 = prior OFF for that profile (not
    ...                                  %     'infinitely smooth'). E.g. 4e-4 km/s/km^2: a curvature of 4e-4 over
    ...                                  %     smooth_len costs 1/2 in log-prior. See lr_common.m.
    ...                                  %   Default [2e-4 9e-5] with smooth_param 'vsv_xi' (line tests); [2e-4 2e-4]
    ...                                  %   with 'vsv_vsh' (4-branch PA5 tests: better than 4e-4 and than off)
    'smooth_param', 'vsv_xi', ...        % profiles smoothed by smooth_sig:
    ...                                  %   'vsv_vsh': [Vsv Vsh], both km/s/km^2; xi smoothed only through Vsh
    ...                                  %   'vsv_xi' (default): [Vsv (km/s/km^2), xi (1/km^2)], independent; sig_xi ~ 2*sig_sv/Vsv
    ...                                  %     (about 2e-4 for 4e-4) is comparable to the 'vsv_vsh' prior
    'smooth_len', 10, ...                % depth interval (km) of one Gaussian curvature term (larger = weaker prior)
    'smooth_hier', false, ...            % true: HIERARCHICAL smoothing - the two curvature strengths are sampled (log-
    ...                                  %   uniform hyperprior on smooth_sig_range) and smooth_sig is not used; false:
    ...                                  %   smooth_sig as set (a user-chosen fixed strength, or 0 = off)
    'smooth_sig_range', [5e-5 5e-3], ... % range of the sampled curvature strengths (smooth_hier = true)
    'vsv_ref_sig', 'step1', ...          % prior toward the reference Vsv (km/s; 0 = off): N(Vsv_ref(z), vsv_ref_sig^2)
    ...                                  %   every vsv_ref_len km between the Moho and zmax, Vsv_ref = the reference
    ...                                  %   model of the prep file (step-1 model; true model in an oracle test).
    ...                                  %   LARGER vsv_ref_sig = WEAKER prior. xi is not affected (lr_common.m)
    'vsv_ref_len', 10, ...               % depth interval (km) of one Gaussian term of that prior (larger = weaker prior)
    ...                                  %   vsv_ref_sig = 'step1': width = the step-1 posterior std (s1_file s1_unc, from a
    ...                                  %   Bayesian step 1) x vsv_ref_scale, floored at vsv_ref_sig_min (vsv_ref_sigz.m);
    ...                                  %   DEFAULT 'step1': the step-1 (D1) posterior carried forward into step 2
    'vsv_ref_scale', 1, 'vsv_ref_sig_min', 0.01, ...
    'ximin', 0.85, 'ximax', 1.15, ...    % uniform prior on the xi control points (default symmetric about 1, prior
    ...                                  %   mean 1 = isotropic; runs before 11/2026 used 0.90-1.20, prior mean 1.05)
    'xi_ref_sig', 0, ...                 % Gaussian prior on xi toward xi_ref_mean (0 = OFF): N(xi_ref_mean, xi_ref_sig^2)
    ...                                  %   every xi_ref_len km between the Moho and zmax, on top of the uniform
    ...                                  %   ximin-ximax. LARGER xi_ref_sig = WEAKER prior (e.g. 0.03-0.05; lr_common.m)
    'xi_ref_mean', 1, ...                % its mean (1 = isotropic; a fixed value, not the reference model's xi)
    'xi_ref_len', 10, ...                % depth interval (km) of one Gaussian term of that prior (larger = weaker prior)
    'xi_ref_hier', true, ...             % true (default): HIERARCHICAL xi prior - its strength sigma_xi is sampled (log-uniform
    ...                                  %   hyperprior on xi_ref_sig_range), so the data set how strongly xi is pulled
    ...                                  %   toward xi_ref_mean; xi_ref_sig is then not used. false: xi_ref_sig as set
    ...                                  %   (a user-chosen fixed strength, or 0 = off)
    'xi_ref_sig_range', [0.005 0.2], ... % range of the sampled sigma_xi (xi_ref_hier = true)
    'waves', [1 2], ...                  % wave types inverted: 1 = Love, 2 = Rayleigh ([2] = Rayleigh only)
    'xi_fixed', false, ...               % true: xi held at the reference model, Vsv only (step-1 waveform version)
    'exact_geom', true, ...              % moveout across the array from great-circle distances (false: local
    ...                                  %   plane wave in x-y, as before; event_G_spec.m)
    'N',        800, ...                 % samples per record (N*dt = 3200 s: earliest overtone to slowest fundamental)
    'noise',    0.03, ...                % synthetic noise std, fraction of the peak band-passed amplitude of each
    ...                                  %   event and wave type (A0; 'internal': of each record's peak)
    'nchains',  4, 'nit', 3000, 'burn', 1500, ...           % plain sampler
    'nens',     4, 'K', 6, 'Tmax', 20, 'pt_nit', 1500, 'pt_burn', 750, ... % parallel tempering (4 ensembles: R-hat between them)
    's2_disp', false, ...                % joint inversion: add the step-1 fundamental-mode Rayleigh phase velocities
    ...                                  %   (opt.s1_file) to the step-2 likelihood, with a sampled error scale
    ...                                  %   (log-uniform on s2_disp_range); s2d_setup.m, disp_loglike_s2.m
    's2_disp_weight', 1, 's2_disp_range', [0.1 10], ...   % weight (< 1: down-weight, e.g. same seismograms)
    's2_disp_outside', true, ...         % s2_disp: also the step-1 periods outside the step-2 dispersion nodes,
    ...                                  %   through their own MINEOS kernels (false: only those inside; before 12/2026)
    's2_disp_sets', [], ...              % further dispersion data in step 2: struct array, one element per set
    ...                                  %   (one wave type, one branch, its own sampled error scale), e.g. Love
    ...                                  %   ambient noise struct('wave','love','branch',0,'file','ant_love.txt'),
    ...                                  %   or a Rayleigh first overtone ('wave','rayleigh','branch',1,...);
    ...                                  %   fields: wave, branch, file (.mat periods/c/cstd or text period c cstd,
    ...                                  %   km/s; '' = synthetic from the true model at 'periods' with relative
    ...                                  %   error 'cstd', 'noise' true, 'seed'), weight, range, kernels
    ...                                  %   ('auto': interpolated from the step-2 nodes when inside them, else own
    ...                                  %   MINEOS kernels at the data periods, any period, e.g. 5 s), name.
    ...                                  %   PT sampler only. See s2d_setup.m
    'pt_start', 'refT1_TNjitter', ...    % start of the PT states: 'prior' (random prior draws); 'ref' (all at the
    ...                                  %   reference model: least-squares B-spline fit of its Vsv and xi with
    ...                                  %   pt_start_k interior points each; oracle tests: the truth);
    ...                                  %   'refT1_TNrandom' (T = 1 at the reference, hotter ones prior draws);
    ...                                  %   'refT1_TNjitter' (T = 1 at the reference, hotter ones at the reference
    ...                                  %   with control-point values perturbed by N(0, pt_jitter); default)
    'pt_start_k', 8, 'pt_jitter', [0.05 0.02], ...   % [Vsv (km/s), xi] std of the jitter
    'p_block', 0, ...                    % fraction of the structural moves that are block moves (lr_common 'propose' move 5):
    ...                                  %   all values of the Vsv or xi profile change together by a*g(z) about a random
    ...                                  %   pivot depth, pattern tilt (+1 above / -1 below), shallow block or deep block;
    ...                                  %   for trade-off ridges between depths. 0 = off (one-point moves only)
    'block_step', 1, 'block_w', 40, ...  % block moves: step = block_step x step_vs / step_xi; ramp width across the pivot (km)
    'p_joint', 0.4, ...                  % fraction of the structural moves that are LEARNED JOINT Vsv + xi moves (joint_move.m;
    ...                                  %   PT sampler): the covariance of the T = 1 [Vsv; xi] profiles on joint_ng depths
    ...                                  %   (last joint_win states from iteration joint_start on, every joint_every
    ...                                  %   iterations once joint_nmin states are in) is learned in the burn-in; moves
    ...                                  %   along one of its joint_J leading eigenvectors, step adapted toward an acceptance
    ...                                  %   of joint_acc; all frozen after the burn-in (and carried into the sampling run).
    ...                                  %   For the xi trade-off ridge, which is flat only when Vsv follows xi. 0 = off
    ...                                  %   (default 0.4 with joint_mode 'both', joint_nT 3: line tests)
    'joint_ng', 35, 'joint_win', 300, 'joint_start', 50, 'joint_every', 50, 'joint_nmin', 100, ...
    'joint_J', 4, 'joint_step', 1, 'joint_acc', 0.3, ...
    'joint_mode', 'both', ...            % joint move directions: 'cov' (covariance of recent states, above), 'hess' (the
    ...                                  %   local trade-off worked out by the sampler: finite-difference Hessian of the
    ...                                  %   log-posterior of the T = 1 state in joint_hess_nb hat functions of depth for
    ...                                  %   Vsv and xi, at iteration joint_hess_start and every joint_hess_every after it;
    ...                                  %   all its eigenvectors with their Laplace widths; central differences, each step
    ...                                  %   shrunk until its second difference is <= joint_hess_dL log units; about
    ...                                  %   1 + 2n + 2n(n-1) likelihoods for n = 2 nb, ~200 for nb = 5) or 'both' (default)
    'joint_nT', 3, ...                   % 'cov': pool the states of the joint_nT coolest temperatures (1 = T = 1 only)
    'joint_hess_nb', 5, 'joint_hess_h', [0.005 0.002], ...   % 'hess': basis size; finite-difference steps [Vsv km/s, xi]
    'joint_hess_start', 150, 'joint_hess_every', 150, 'joint_hess_dL', 50, ...
    'joint_wcap', 0.1, ...               % joint move: no direction proposes a standard deviation above this fraction of
    ...                                  %   the prior range (vsmax - vsmin, ximax - ximin); also caps the Hessian widths (Inf = off)
    'start_true', false, ...             % oracle start test: the 'reference' of pt_start is the true model (the
    ...                                  %   priors and the linearization stay at the step-1 reference)
    'thin',     5, ...                   % save every thin-th iteration after burn-in (both samplers; T = 1 only for
    ...                                  %   parallel tempering): (pt_nit - pt_burn)/thin samples per ensemble
    ...                                  %   (150 for the defaults; 600 pooled). Fixed spacing, not set from the
    ...                                  %   autocorrelation; do not change it when resuming a run from checkpoints
    'parallel', [], ...                  % D3 chains/ensembles over a MATLAB pool: [] = MATLAB's rule (open or
    ...                                  %   auto-created pool), true = start one (par_workers.m), false = serial
    'par_workers', [], ...               % maximum pool workers for D3 ([] = one per chain/ensemble)
    'close_figs', [], ...                % close figures after saving them (and 'close all' at the start):
    ...                                  %   [] = auto (true headless: Octave or MATLAB -batch/-nodisplay;
    ...                                  %   false in interactive MATLAB), or true / false (fig_close_mode.m)
    'plot_fontsize', 15 ...              % font size (pt) of all plot axes (tick labels, axis labels, titles);
    ...                                  %   set as the default for new axes (plot_font_defaults.m)
    ));
plot_font_defaults(opt.plot_fontsize);
setappdata(0, 'RL_close_figs', opt.close_figs);      % read by fig_close_mode.m
fcb_ = wave_band(opt.fc, 0);
if 1000*fcb_(4) > opt.maxF, error('opt.fc: f4 = %g mHz is above the mode tables (opt.maxF = %g mHz): raise maxF', 1000*fcb_(4), opt.maxF); end
clear fcb_
if ~strcmp(opt.s1_start_model, 'pa5_iso'), error('opt.s1_start_model must be ''pa5_iso'' (the PREM start was removed)'); end
if isempty(opt.s1_start), opt.s1_start = 'RLinv_pa5iso'; end
if isempty(opt.ref_qmod), opt.ref_qmod = opt.trueid; end
% run tag, project tag and figure folder: set automatically unless given.
% An automatic value is remembered (opt.tag_auto_, opt.outdir_auto_) and
% recomputed on the next call, so an opt left in the (MATLAB) workspace by an
% earlier run does not keep a stale tag after opt.sampler changes; a tag or
% outdir set by hand is kept.
% With opt.project_tag set (by hand), the automatic tag is '_<project_tag>';
% otherwise '_<sampler>', and the project tag is the run tag without '_'.
pt_user_ = ~isempty(opt.project_tag) && ~(isfield(opt, 'project_tag_auto_') && strcmp(opt.project_tag, opt.project_tag_auto_));
if ~isfield(opt, 'tag') || (isfield(opt, 'tag_auto_') && strcmp(opt.tag, opt.tag_auto_))
    if pt_user_, opt.tag = ['_' opt.project_tag]; else, opt.tag = ['_' opt.sampler]; end
    opt.tag_auto_ = opt.tag;
end
if ~pt_user_
    opt.project_tag = regexprep(opt.tag, '^_', ''); opt.project_tag_auto_ = opt.project_tag;
end
clear pt_user_
if ~isfield(opt, 'outdir') || (isfield(opt, 'outdir_auto_') && strcmp(opt.outdir, opt.outdir_auto_))
    opt.outdir = ['figs' opt.tag]; opt.outdir_auto_ = opt.outdir;
end
clear here_ mdir_
