% D1_STEP1_BAYESIAN_DISP  Step 1 of the two-step inversion, Bayesian
% dispersion-only version (alternative to D1_step1_rayleigh_isotropic_inv.m).
%
% Transdimensional Bayesian (rjMcMC) inversion of fundamental-mode Rayleigh
% wave phase velocities for Vsv ONLY, with the dispersion-only framework of
% D7 (functions/run_disp_inv.m, lr_common.m): B-spline Vsv profile between
% the Moho (opt.s1b_zmin km below the seafloor) and opt.s1b_zmax, bottom
% tied to the starting model, uniform priors; the linearized MINEOS
% dispersion about the starting model, re-linearized opt.s1b_lin_updates
% times about the posterior mean. Like the linearized D1, the starting
% model's xi, Vpv/Vsv, Vph/Vsh, rho/Vsv and eta are kept exactly
% (cfg.xi_fixed; s1_card_from_vsv.m), so the result has the same form.
% Faster than the waveform version; for users who have measured 1-D
% Rayleigh dispersion (e.g. with ASWMS-Q).
%
% Data (opt.s1b_disp_file):
%   ''   synthetic: MINEOS branch-0 phase velocities of the true model (PA5)
%        at opt.s1_periods, error opt.s1_cstd (fraction of c), plus
%        Gaussian noise of that std (opt.s1b_noise, default true; seed
%        opt.s1b_noise_seed); without noise the posterior is centred on an
%        exact fit
%   file .mat with periods (s), c and cstd (km/s), or a text file with
%        three columns: period (s), c, cstd (km/s)
% Starting model: as in D1 (isotropic PA5 without lid/LVZ, opt.s1_start_model = 'pa5_iso').
%
% Optional Love data and radial anisotropy (opt.s1b_love, default [] = off):
% a struct with the fields of a step-2 dispersion set (s2d_setup.m) for
% fundamental-mode Love phase velocities, e.g. ambient noise at 5-7 s:
%   periods (s) and cstd (fraction of c; default 0.005) for synthetic data
%   (MINEOS truth + Gaussian noise of that std if noise = true, default;
%   seed, default 1), or file (.mat with periods, c, cstd in km/s, or a
%   text file with those three columns); range: range of the Love error
%   multiplier (default opt.s1b_noise_range; [1 1] = fixed at 1).
% Then xi = (Vsh/Vsv)^2 is sampled too (B-spline, kx <= kv, opt.s1b_kxmax,
% default 15; uniform prior opt.ximin-ximax), with the step-2 prior toward
% xi = opt.xi_ref_mean (1): opt.xi_ref_hier (true: strength sampled on
% opt.xi_ref_sig_range) or opt.xi_ref_sig, per opt.xi_ref_len km, so the
% data add anisotropy only where they need it. The Love and Rayleigh errors
% have separate sampled multipliers. The linearization covers both wave
% types at the union of the periods (mode tables up to 1.05/min(T) Hz);
% card_final carries the posterior-mean Vsv and xi (Vsh = Vsv sqrt(xi)).
% Saved in addition: love (periodsL, cobsL, cstdL, cstartL, cpreL, label)
% and s1_unc.xi_* (mean, std, p05..p95, samples) and s1_unc.cL_* (fit).
%
% Optional ambient-noise Rayleigh data (opt.s1b_rayleigh_an, default [] =
% none): a struct array, one element per data set, with the fields
%   name, branch (MINEOS branch: 0 fundamental, 1 first overtone; in an
%   ocean model the MINEOS branch 0 at 5-10 s is the slow seafloor mode,
%   1.6-2 km/s, and branch 1 the ambient-noise first overtone, 3.5-4.2
%   km/s), periods, cstd (default 0.005), noise (true), seed (1 + set
%   number), file, range (error-multiplier range; default
%   opt.s1b_noise_range), as opt.s1b_love. Each set is its own column of
%   the linearization (s1_lin_at.m, kernels of its branch; periods may
%   repeat between sets) and has its own sampled error multiplier
%   (run_disp_inv.m mc.disp_groups). E.g. the first overtone at 5-10 s and
%   the fundamental mode at 13-20 s, which pin Vsv at 7-40 km so that
%   Love data can be fit with xi rather than with an isotropic speed-up.
% Saved in addition: rayleigh_an (struct array: name, branch, periods,
% cobs, cstd, cstart, cpre, ctrue, c_p05..c_p95, noise_mult, label); figure
% step1_bayes_disp_rayleigh_an.png.
%
% Output (same as D1, so D2 can follow either): CARDS/<opt.s1_final>.card
% from the posterior mean Vsv, opt.s1_file (step1_result.mat) with the D1
% fields plus
%   method   'bayes_disp'
%   s1_unc   z (km below the seafloor), vsv_mean, vsv_std, vsv_p05,
%            vsv_p50, vsv_p95 (km/s) on zplot, the posterior samples
%            (vsv_samples, thinned), rhat (per depth), the stage history
% and figs_step1_bayes_disp/ (profile with the posterior band, dispersion
% fit). The posterior std (s1_unc.vsv_std) can be used for the step-2 Vsv
% prior (opt.vsv_ref_sig = 'step1').
%
% Noise level: the data errors are multiplied by a sampled factor
% (opt.s1b_noise_hier, default true; log-uniform hyperprior on
% opt.s1b_noise_range, default [0.1 10]), so the data decide how well they
% can be fit; its posterior is saved (s1_unc.noise_mult) and the scaled
% error bars are drawn next to the assumed ones. Smoothing: a fixed
% curvature strength opt.s1b_smooth_sig (default 4e-4 km/s/km^2; 0 = off;
% in tests with PA5 it gave a smooth profile with narrow bands that miss
% sharp structure such as the lid step, while 0 gave calibrated
% uncertainties); opt.s1b_smooth_hier
% = true samples it instead (not recommended: in tests the sampled strength
% ran down to the bottom of opt.smooth_sig_range and the posterior became
% overconfident). No prior toward a reference Vsv.
%
% Options (opt.s1b_*): disp_file (''), noise (true), noise_seed (1),
% noise_hier (true), noise_range ([0.1 10]),
% zmin (7), zmax (350; km below the seafloor), vsmin/vsmax (3.8/5.0 km/s),
% kvmax (15), outdir ('figs_step1_bayes_disp'), love ([]), kxmax (15), smooth_sig (4e-4; fixed curvature strength on Vsv, 0 = off,
% lr_common.m), smooth_hier (false),
% chains (4), nit (20000), burn (10000), lin_updates (2),
% parallel (false; true = the chains of each stage in parallel over a MATLAB
% parallel pool, s1b_run_chains.m; see D1_step1_Bayesian_disp_parallel.m),
% workers (= chains; maximum number of pool workers).
%
% Next: D2_step2_prep_mineos_idagrn.m

parameters_RL;
if fig_close_mode, close all; end
if exist('OCTAVE_VERSION', 'builtin'), set(0, 'defaultfigurevisible', 'off'); end
mdir = opt.mdir; here = pwd;
cleanupObj = onCleanup(@() cd(here));
od = optget(opt, 's1b_outdir', 'figs_step1_bayes_disp'); if ~exist(od, 'dir'), mkdir(od); end
g = @(f, d) optget(opt, f, d);

%% models (as in D1)
card_true = read_model_card(fullfile(mdir, 'CARDS', [opt.trueid '.card']));
card_start = pa5_iso_ref_card(card_true, opt.zmoho, opt.s1_zlin);
write_MINEOS_mod(card_start, fullfile(mdir, 'CARDS', [opt.s1_start '.card']));
copyfile(fullfile(mdir, 'CARDS', [opt.ref_qmod '.qmod']), fullfile(mdir, 'CARDS', [opt.s1_start '.qmod']));
card_start = read_model_card(fullfile(mdir, 'CARDS', [opt.s1_start '.card']));
zw = max(card_start.z(card_start.vsv == 0 & card_start.z < 20));     % water depth (km)

%% data
fdat = g('s1b_disp_file', '');
if isempty(fdat)
    periods = opt.s1_periods(:);
    cobs = s1_phv_locked(mdir, opt.trueid, 'R', periods);
    cstd = opt.s1_cstd * cobs;
    if g('s1b_noise', true)
        rs_ = rng; rng(g('s1b_noise_seed', 1));        % (rng, not the legacy randn('state'): MATLAB forbids rng after it)
        cobs = cobs + cstd .* randn(size(cobs)); rng(rs_);
    end
    dlabel = sprintf('synthetic (PA5), %.2f%% error', 100*opt.s1_cstd);
    if g('s1b_noise', true), dlabel = [dlabel sprintf(' + noise (seed %d)', g('s1b_noise_seed', 1))]; end
elseif any(regexp(fdat, '\.mat$'))
    D_ = load(fdat); periods = D_.periods(:); cobs = D_.c(:); cstd = D_.cstd(:); dlabel = fdat;
else
    D_ = load(fdat); periods = D_(:, 1); cobs = D_(:, 2); cstd = D_(:, 3); dlabel = fdat;
end
[periods, io_] = sort(periods); cobs = cobs(io_); cstd = cstd(io_);
% optional Love data (opt.s1b_love): xi sampled too
sL_ = g('s1b_love', []); dolove = ~isempty(sL_);
if dolove
    gl = @(f, d) optget(sL_, f, d);
    if isempty(gl('file', ''))
        periodsL = sort(gl('periods', [5 6 7])); periodsL = periodsL(:);
        cobsL = s1_phv_locked(mdir, opt.trueid, 'L', periodsL);
        cstdL = gl('cstd', 0.005) * cobsL;
        if gl('noise', true)
            rs_ = rng; rng(gl('seed', 1)); cobsL = cobsL + cstdL .* randn(size(cobsL)); rng(rs_);
        end
        dlabelL = sprintf('synthetic (PA5), %.2f%% error', 100*gl('cstd', 0.005));
        if gl('noise', true), dlabelL = [dlabelL sprintf(' + noise (seed %d)', gl('seed', 1))]; end
    else
        fL = gl('file', '');
        if any(regexp(fL, '\.mat$')), D_ = load(fL); periodsL = D_.periods(:); cobsL = D_.c(:); cstdL = D_.cstd(:);
        else, D_ = load(fL); periodsL = D_(:, 1); cobsL = D_(:, 2); cstdL = D_(:, 3); end
        [periodsL, io_] = sort(periodsL); cobsL = cobsL(io_); cstdL = cstdL(io_); dlabelL = fL;
    end
end

% optional ambient-noise Rayleigh sets (opt.s1b_rayleigh_an), each its own column
sX_ = g('s1b_rayleigh_an', []); nX = numel(sX_);
rayleigh_an = struct('name', {}, 'branch', {}, 'periods', {}, 'cobs', {}, 'cstd', {}, 'label', {});
for k = 1:nX
    gx = @(f, d) optget(sX_(k), f, d);
    br_ = gx('branch', 0);
    if isempty(gx('file', ''))
        P_ = sort(gx('periods', [])); P_ = P_(:);
        c_ = s1_phv_locked(mdir, opt.trueid, 'R', P_, br_); s_ = gx('cstd', 0.005) * c_;
        lb_ = sprintf('synthetic (PA5), %.2f%% error', 100*gx('cstd', 0.005));
        if gx('noise', true)
            rs_ = rng; rng(gx('seed', 1 + k)); c_ = c_ + s_ .* randn(size(c_)); rng(rs_);
            lb_ = [lb_ sprintf(' + noise (seed %d)', gx('seed', 1 + k))]; %#ok<AGROW>
        end
    else
        fX = gx('file', '');
        if any(regexp(fX, '\.mat$')), D_ = load(fX); P_ = D_.periods(:); c_ = D_.c(:); s_ = D_.cstd(:);
        else, D_ = load(fX); P_ = D_(:, 1); c_ = D_(:, 2); s_ = D_(:, 3); end
        [P_, io_] = sort(P_); c_ = c_(io_); s_ = s_(io_); lb_ = fX;
    end
    rayleigh_an(k) = struct('name', gx('name', sprintf('Rayleigh n=%d AN', br_)), 'branch', br_, ...
        'periods', P_, 'cobs', c_, 'cstd', s_, 'label', lb_); %#ok<SAGROW>
end

%% model space and sampler settings (Vsv only)
zmin = g('s1b_zmin', 7); zmax = g('s1b_zmax', 350); zplot = (0:2:400)';
cfg = struct('zmin', zmin, 'zmax', zmax, 'moho', zmin, 'zw', zw, 'xi_fixed', ~dolove);
cp_ = @(f) card_at_depth(card_start, f, zplot + zw)/1000;
cfg.refp = struct('z', zplot, 'vsv', cp_('vsv'), 'vsh', cp_('vsh'), 'eta', card_at_depth(card_start, 'eta', zplot + zw));
mc = struct('kvmin', 0, 'kvmax', g('s1b_kvmax', 15), 'kxmin', 0, 'kxmax', 0, ...
    'vsmin', g('s1b_vsmin', 3.8), 'vsmax', g('s1b_vsmax', 5.0), 'ximin', 0.85, 'ximax', 1.15, 'p_xi', 0, ...
    'step_vs', 0.03, 'step_xi', 0.01, 'step_z', 10, 'eta_free', false, ...
    'smooth_sig', g('s1b_smooth_sig', 4e-4)*[1 1], 'smooth_param', 'vsv_vsh', 'smooth_len', 10, ...
    'smooth_hier', g('s1b_smooth_hier', false), 'smooth_sig_range', g('smooth_sig_range', [5e-5 5e-3]), ...
    'disp_noise_hier', g('s1b_noise_hier', true), 'disp_noise_range', g('s1b_noise_range', [0.1 10]));
if dolove                                           % xi sampled, with the step-2 prior toward xi_ref_mean
    mc.disp_noise_range = [optget(sL_, 'range', mc.disp_noise_range); mc.disp_noise_range];   % Love error-scale range ([1 1] = fixed)
    mc.kxmax = g('s1b_kxmax', 15); mc.p_xi = 0.4;
    mc.ximin = g('ximin', 0.85); mc.ximax = g('ximax', 1.15);
    mc.xi_ref_sig = g('xi_ref_sig', 0); mc.xi_ref_mean = g('xi_ref_mean', 1); mc.xi_ref_len = g('xi_ref_len', 10);
    mc.xi_ref_hier = g('xi_ref_hier', true); mc.xi_ref_sig_range = g('xi_ref_sig_range', [0.005 0.2]);
end
if nX > 0                                           % one error multiplier per ambient-noise set (groups 3..)
    nr_ = mc.disp_noise_range; if size(nr_, 1) == 1, nr_ = [nr_; nr_]; end
    for k = 1:nX, nr_(2 + k, :) = optget(sX_(k), 'range', g('s1b_noise_range', [0.1 10])); end
    mc.disp_noise_range = nr_;                      % (groups: mc.disp_groups, set with the data below)
end
nch = g('s1b_chains', 4); nit = g('s1b_nit', 20000); burn = g('s1b_burn', 10000); thin = 20;
nup = g('s1b_lin_updates', 2);
nwork = 0;                                          % parallel chains (MATLAB Parallel Computing Toolbox)
if g('s1b_parallel', false), nwork = g('s1b_workers', nch); end
% period grid: the union of all periods; columns of the Rayleigh data: 1 = the
% array data (branch 0), 1 + k = ambient-noise set k (its own branch); data NaN where absent
Tx_ = arrayfun(@(x) x.periods(:), rayleigh_an, 'UniformOutput', false); Tx_ = vertcat(Tx_{:});
Tall = periods; if dolove, Tall = [Tall; periodsL]; end
Tall = unique([Tall; Tx_]); NT = numel(Tall); ncol = 1 + nX;
rbr = [0, arrayfun(@(x) x.branch, rayleigh_an)];
[~, iR] = ismember(periods, Tall); wts = [0 1];
CLd = NaN(NT, ncol); sLr_ = NaN(NT, ncol);
if dolove
    [~, iL] = ismember(periodsL, Tall); CLd(iL, 1) = cobsL; sLr_(iL, 1) = cstdL ./ cobsL; wts = [1 1];
end
CRd = NaN(NT, ncol); sR_ = NaN(NT, ncol);
CRd(iR, 1) = cobs; sR_(iR, 1) = cstd ./ cobs;
iX = cell(1, nX);
for k = 1:nX
    [~, iX{k}] = ismember(rayleigh_an(k).periods, Tall);
    CRd(iX{k}, 1 + k) = rayleigh_an(k).cobs; sR_(iX{k}, 1 + k) = rayleigh_an(k).cstd ./ rayleigh_an(k).cobs;
end
if nX > 0, mc.disp_groups = {ones(NT, ncol), repmat([2, 2 + (1:nX)], NT, 1)}; end
sig = {sLr_, sR_};                                  % relative errors (Love not used without opt.s1b_love)

%% sampling, re-linearized about the posterior mean
card_lin = card_start; hist_ = struct('stage', {}, 'dvsv_rms', {}, 'chi2', {});
for stg = 0:nup
    [lin, cR0, ~, cL0] = s1_lin_at(mdir, card_lin, opt.s1_work, opt.ref_qmod, Tall, opt.maxF, zw, zmin, zmax, dolove, rbr);
    cfg.lin = lin; cfg.need = isfinite(cR0) & isfinite(cL0);
    if stg == 0                                     % bottom tied to the starting model at zmax
        [~, ib_] = max(lin.z); cfg.vbot = lin.vsv0(ib_); cfg.xbot = (lin.vsh0(ib_)/lin.vsv0(ib_))^2;
        cstart = cR0(iR, 1); idx = lin.idx; zn = lin.z;
        if dolove, cstartL = cL0(iL, 1); end
        for k = 1:nX, rayleigh_an(k).cstart = cR0(iX{k}, 1 + k); end
    end
    tic;                                            % the chains (in parallel with opt.s1b_parallel)
    R = s1b_run_chains(nch, 500 + 10*stg + (1:nch), nwork, CLd, CRd, sig, cfg, mc, ...
                       Tall, 1./Tall, ncol, zplot, nit, burn, thin, wts);
    V = cell2mat(cellfun(@(x) x.vsv, R', 'UniformOutput', false));
    vmean = mean(V, 2);
    vnew = s1_vsv_at_nodes(zplot, vmean, zn, zmin, zmax);
    dv = vnew - lin.vsv0;
    CRs = cell2mat(cellfun(@(x) reshape(x.CR(:, 1, :), NT, []), R', 'UniformOutput', false)); CRs = CRs(iR, :);
    chi2 = mean(((mean(CRs, 2) - cobs)./cstd).^2); xnew = []; chi2L = NaN;
    if dolove
        XI = cell2mat(cellfun(@(x) x.xi, R', 'UniformOutput', false)); ximean = mean(XI, 2);
        xnew = s1_vsv_at_nodes(zplot, ximean, zn, zmin, zmax);
        CLs = cell2mat(cellfun(@(x) reshape(x.CL(:, 1, :), NT, []), R', 'UniformOutput', false)); CLs = CLs(iL, :);
        chi2L = mean(((mean(CLs, 2) - cobsL)./cstdL).^2);
    end
    hist_(end+1) = struct('stage', stg, 'dvsv_rms', sqrt(mean(dv.^2)), 'chi2', chi2); %#ok<SAGROW>
    fprintf('stage %d (%.0f s): posterior mean - linearization model, rms %.3f km/s; reduced chi^2 (linearized) %.2f; acceptance %s\n', ...
        stg, toc, hist_(end).dvsv_rms, chi2, mat2str(round(100*cellfun(@(x) x.acc, R'))/100));
    if dolove, fprintf('    Love: reduced chi^2 (linearized) %.2f; xi at 7-60 km (posterior mean): %s\n', chi2L, ...
            mat2str(round(1000*interp1(zplot, ximean, [7 15 30 45 60]'))'/1000)); end
    CXs = cell(1, nX);
    for k = 1:nX
        CXs{k} = cell2mat(cellfun(@(x) reshape(x.CR(iX{k}, 1 + k, :), numel(iX{k}), []), R', 'UniformOutput', false));
        fprintf('    %s: reduced chi^2 (linearized) %.2f\n', rayleigh_an(k).name, ...
            mean(((mean(CXs{k}, 2) - rayleigh_an(k).cobs)./rayleigh_an(k).cstd).^2));
    end
    card_lin = s1_card_from_vsv(card_start, idx, vnew, xnew);
end

%% result: posterior statistics and the step-1 card
in = zplot >= zmin & zplot <= zmax;
q = sort(V, 2); ns = size(q, 2); pc = @(p) q(:, max(1, round(p*ns)));
rh = NaN(numel(zplot), 1);
for i = find(in)'
    X = cell2mat(cellfun(@(x) x.vsv(i, :)', R', 'UniformOutput', false)); rh(i) = gr_rhat(X);
end
qc = sort(CRs, 2); nsc = size(qc, 2); pcc = @(p) qc(:, max(1, round(p*nsc)));   % predicted dispersion (last stage, linearized)
lam = sort(cell2mat(cellfun(@(x) x.lam(:, 2), R, 'UniformOutput', false)));   % Rayleigh noise multiplier (1 if not sampled)
nml = struct('median', median(lam), 'p05', lam(max(1, round(0.05*numel(lam)))), 'p95', lam(round(0.95*numel(lam))), ...
    'sampled', mc.disp_noise_hier);
kvs = cell2mat(cellfun(@(x) x.kv(:), R, 'UniformOutput', false));   % interior Vsv control points
kvst = struct('median', median(kvs), 'p05', prctile_(kvs', 5), 'p95', prctile_(kvs', 95));
ssv = sort(cell2mat(cellfun(@(x) x.ss(:, 1), R, 'UniformOutput', false)));   % sampled Vsv curvature strength (NaN if fixed)
ssv = ssv(isfinite(ssv)); sms = struct('sampled', mc.smooth_hier, 'median', NaN, 'p05', NaN, 'p95', NaN);
if ~isempty(ssv), sms.median = median(ssv); sms.p05 = ssv(max(1, round(0.05*numel(ssv)))); sms.p95 = ssv(round(0.95*numel(ssv))); end
s1_unc = struct('z', zplot, 'vsv_mean', vmean, 'vsv_std', std(V, 0, 2), 'vsv_p05', pc(0.05), 'vsv_p16', pc(0.16), ...
    'vsv_p50', pc(0.5), 'vsv_p84', pc(0.84), 'vsv_p95', pc(0.95), 'vsv_samples', V(:, 1:max(1, floor(ns/400)):end), ...
    'c_p05', pcc(0.05), 'c_p16', pcc(0.16), 'c_p84', pcc(0.84), 'c_p95', pcc(0.95), ...
    'rhat', rh, 'stages', hist_, 'zmin', zmin, 'zmax', zmax, 'data', dlabel, 'noise_mult', nml, 'smooth_sig', sms, 'kv', kvst);
love = struct();
if dolove                                           % xi posterior and the Love fit
    qx = sort(XI, 2); px = @(p) qx(:, max(1, round(p*size(qx, 2))));
    s1_unc.xi_mean = ximean; s1_unc.xi_std = std(XI, 0, 2); s1_unc.xi_p05 = px(0.05); s1_unc.xi_p16 = px(0.16);
    s1_unc.xi_p50 = px(0.5); s1_unc.xi_p84 = px(0.84); s1_unc.xi_p95 = px(0.95);
    s1_unc.xi_samples = XI(:, 1:max(1, floor(ns/400)):end);
    ql = sort(CLs, 2); pl = @(p) ql(:, max(1, round(p*size(ql, 2))));
    s1_unc.cL_p05 = pl(0.05); s1_unc.cL_p16 = pl(0.16); s1_unc.cL_p84 = pl(0.84); s1_unc.cL_p95 = pl(0.95);
    lamL = sort(cell2mat(cellfun(@(x) x.lam(:, 1), R, 'UniformOutput', false)));
    s1_unc.noise_mult_love = struct('median', median(lamL), 'p05', lamL(max(1, round(0.05*numel(lamL)))), ...
        'p95', lamL(round(0.95*numel(lamL))));
    xs_ = cell2mat(cellfun(@(x) x.xs(:), R, 'UniformOutput', false)); xs_ = xs_(isfinite(xs_));
    if ~isempty(xs_), s1_unc.xi_ref_sig = struct('median', median(xs_), 'p05', prctile_(xs_', 5), 'p95', prctile_(xs_', 95)); end
    card_final = s1_card_from_vsv(card_start, idx, s1_vsv_at_nodes(zplot, vmean, zn, zmin, zmax), ...
                                  s1_vsv_at_nodes(zplot, ximean, zn, zmin, zmax));
else
    card_final = s1_card_from_vsv(card_start, idx, s1_vsv_at_nodes(zplot, vmean, zn, zmin, zmax));
end
write_MINEOS_mod(card_final, fullfile(mdir, 'CARDS', [opt.s1_final '.card']));
copyfile(fullfile(mdir, 'CARDS', [opt.ref_qmod '.qmod']), fullfile(mdir, 'CARDS', [opt.s1_final '.qmod']));
cpre = s1_phv_locked(mdir, opt.s1_final, 'R', periods);
if dolove
    cpreL = s1_phv_locked(mdir, opt.s1_final, 'L', periodsL);
    love = struct('periodsL', periodsL, 'cobsL', cobsL, 'cstdL', cstdL, 'cstartL', cstartL, 'cpreL', cpreL, 'label', dlabelL);
    fprintf('Love fundamental mode, reduced chi^2 (MINEOS): start %.1f, posterior-mean model %.2f; error multiplier median %.2f [5-95%%: %.2f-%.2f]\n', ...
        mean(((cobsL - cstartL)./cstdL).^2), mean(((cobsL - cpreL)./cstdL).^2), s1_unc.noise_mult_love.median, ...
        s1_unc.noise_mult_love.p05, s1_unc.noise_mult_love.p95);
    if isfield(s1_unc, 'xi_ref_sig'), fprintf('xi prior strength (sampled): median %.3f [5-95%%: %.3f-%.3f]\n', ...
            s1_unc.xi_ref_sig.median, s1_unc.xi_ref_sig.p05, s1_unc.xi_ref_sig.p95); end
end
RX_ = cell(1, nX);
for k = 1:nX                                        % ambient-noise Rayleigh sets: fit and error multipliers
    X_ = rayleigh_an(k);
    X_.cpre = s1_phv_locked(mdir, opt.s1_final, 'R', X_.periods, X_.branch);
    X_.ctrue = s1_phv_locked(mdir, opt.trueid, 'R', X_.periods, X_.branch);
    qx_ = sort(CXs{k}, 2); px_ = @(p) qx_(:, max(1, round(p*size(qx_, 2))));
    X_.c_p05 = px_(0.05); X_.c_p16 = px_(0.16); X_.c_p84 = px_(0.84); X_.c_p95 = px_(0.95);
    lx_ = sort(cell2mat(cellfun(@(x) x.lam(:, 2 + k), R, 'UniformOutput', false)));
    X_.noise_mult = struct('median', median(lx_), 'p05', lx_(max(1, round(0.05*numel(lx_)))), 'p95', lx_(round(0.95*numel(lx_))));
    RX_{k} = X_;
    fprintf('%s (branch %d), reduced chi^2 (MINEOS): start %.1f, posterior-mean model %.2f; error multiplier median %.2f [5-95%%: %.2f-%.2f]\n', ...
        X_.name, X_.branch, mean(((X_.cobs - X_.cstart)./X_.cstd).^2), mean(((X_.cobs - X_.cpre)./X_.cstd).^2), ...
        X_.noise_mult.median, X_.noise_mult.p05, X_.noise_mult.p95);
end
if nX > 0, rayleigh_an = [RX_{:}]; end
discs = []; method = 'bayes_disp';
fprintf('Rayleigh fundamental mode, reduced chi^2 (MINEOS): start %.1f, posterior-mean model %.2f\n', ...
    mean(((cobs - cstart)./cstd).^2), mean(((cobs - cpre)./cstd).^2));
if mc.disp_noise_hier
    fprintf('data error multiplier (sampled): median %.2f [5-95%%: %.2f-%.2f]; reduced chi^2 with the scaled errors %.2f\n', ...
        nml.median, nml.p05, nml.p95, mean(((cobs - cpre)./(nml.median*cstd)).^2));
end
if mc.smooth_hier
    fprintf('smoothing strength (sampled): median %.2e [5-95%%: %.2e-%.2e] km/s/km^2 (hyperprior range %s)\n', ...
        sms.median, sms.p05, sms.p95, mat2str(mc.smooth_sig_range));
end
fprintf('interior Vsv control points: median %g [5-95%%: %g-%g]\n', kvst.median, kvst.p05, kvst.p95);
fprintf('Vsv posterior: R-hat median %.2f (max %.2f); std median %.3f km/s\n', median(rh(in & isfinite(rh))), max(rh(in & isfinite(rh))), median(s1_unc.vsv_std(in)));
save(opt.s1_file, 'card_start', 'card_final', 'card_true', 'cobs', 'cstd', ...
     'cstart', 'cpre', 'periods', 'discs', 'opt', 'method', 's1_unc', 'love', 'rayleigh_an');

%% figures
cpt = @(c, f) card_at_depth(c, f, zplot + zw)/1000;
fig = numbered_figure(3002, 'position', [50 50 2100 650]);
subplot(1, 3, 1); hold on; box on;
fill([s1_unc.vsv_p05(in); flipud(s1_unc.vsv_p95(in))], [zplot(in); flipud(zplot(in))], [0.80 0.88 1], 'edgecolor', 'none');
fill([s1_unc.vsv_p16(in); flipud(s1_unc.vsv_p84(in))], [zplot(in); flipud(zplot(in))], [0.55 0.70 0.95], 'edgecolor', 'none');
h1 = plot(cpt(card_true, 'vsv'), zplot, 'r-', 'linewidth', 2);
h2 = plot(cpt(card_start, 'vsv'), zplot, 'g-', 'linewidth', 1.5);
h3 = plot(vmean, zplot, 'b-', 'linewidth', 2);
set(gca, 'ydir', 'reverse'); ylim([0 400]); xlim([3.8 5]);
xlabel('V_{SV} (km/s)'); ylabel('Depth below seafloor (km)');
legend([h1 h2 h3], {'true (PA5)', 'start', 'posterior mean'}, 'location', 'southwest');
title('Step 1, Bayesian (dispersion): V_{SV} (shaded: 5-95%, 16-84%)');
subplot(1, 3, 2); hold on; box on;
fill([periods; flipud(periods)], [s1_unc.c_p05; flipud(s1_unc.c_p95)], [0.80 0.88 1], 'edgecolor', 'none');
fill([periods; flipud(periods)], [s1_unc.c_p16; flipud(s1_unc.c_p84)], [0.55 0.70 0.95], 'edgecolor', 'none');
hd = errorbar(periods, cobs, 2*cstd, 'ko');
hn = errorbar(periods*1.015, cobs, 2*nml.median*cstd, 'r.');            % posterior scaled errors (slightly offset)
set(hn, 'linewidth', 1.5);
hs = plot(periods, cstart, 'g-', 'linewidth', 1.5); hp = plot(periods, cpre, 'b-', 'linewidth', 1.5);
xlabel('Period (s)'); ylabel('Rayleigh phase velocity (km/s)');
legend([hd hn hs hp], {'data, assumed 2\sigma', ['posterior scaled 2\sigma (x' sprintf('%.2f', nml.median) ')'], 'start', ...
    'posterior mean model (MINEOS)'}, 'location', 'southeast');
title({sprintf('Data: %s', dlabel), 'shaded: posterior predicted 5-95%, 16-84% (linearized)'}, 'interpreter', 'none');
KVC = cellfun(@(x) x.kv, R, 'UniformOutput', false); KVMAX = mc.kvmax;
subplot(1, 3, 3); hold on; box on;                     % control points per chain (as D4's fig2)
cc_ = lines(max(numel(KVC), 7)); hk_ = zeros(1, numel(KVC)); lk_ = cell(1, numel(KVC));
for ic_ = 1:numel(KVC)
    cnt_ = accumarray(KVC{ic_}(:) + 1, 1, [KVMAX+1 1]) / numel(KVC{ic_});
    hk_(ic_) = plot(0:KVMAX, cnt_, '-o', 'color', cc_(ic_,:), 'markerfacecolor', cc_(ic_,:), 'markersize', 4);
    lk_{ic_} = sprintf('chain %d (median %g)', ic_, median(KVC{ic_}));
end
xlim([-0.5 KVMAX+0.5]); xlabel('interior V_{SV} control points'); ylabel('fraction of samples');
legend(hk_, lk_, 'location', 'northeast'); title('V_{SV} control points per chain');
save_figure(fig, fullfile(od, 'step1_bayes_disp.png'), 110); if fig_close_mode, close(fig); end
if dolove                                           % xi, Vsh and the Love fit
    fig = numbered_figure(3003, 'position', [50 50 2100 650]);
    xt_ = (cpt(card_true, 'vsh')./cpt(card_true, 'vsv')).^2;
    subplot(1, 3, 1); hold on; box on;
    fill([s1_unc.xi_p05(in); flipud(s1_unc.xi_p95(in))], [zplot(in); flipud(zplot(in))], [0.80 0.88 1], 'edgecolor', 'none');
    fill([s1_unc.xi_p16(in); flipud(s1_unc.xi_p84(in))], [zplot(in); flipud(zplot(in))], [0.55 0.70 0.95], 'edgecolor', 'none');
    h1 = plot(xt_, zplot, 'r-', 'linewidth', 2); h3 = plot(s1_unc.xi_mean, zplot, 'b-', 'linewidth', 2);
    plot([1 1], [0 400], 'k:');
    set(gca, 'ydir', 'reverse'); ylim([0 400]); xlim([mc.ximin mc.ximax]);
    xlabel('\xi = (V_{SH}/V_{SV})^2'); ylabel('Depth below seafloor (km)');
    legend([h1 h3], {'true (PA5)', 'posterior mean'}, 'location', 'southwest');
    title('Step 1: \xi (shaded: 5-95%, 16-84%)');
    subplot(1, 3, 2); hold on; box on;
    VH = V .* sqrt(XI); qh = sort(VH, 2); ph = @(p) qh(in, max(1, round(p*size(qh, 2))));
    fill([ph(0.05); flipud(ph(0.95))], [zplot(in); flipud(zplot(in))], [0.80 0.88 1], 'edgecolor', 'none');
    fill([ph(0.16); flipud(ph(0.84))], [zplot(in); flipud(zplot(in))], [0.55 0.70 0.95], 'edgecolor', 'none');
    h1 = plot(cpt(card_true, 'vsh'), zplot, 'r-', 'linewidth', 2); h2 = plot(cpt(card_start, 'vsh'), zplot, 'g-', 'linewidth', 1.5);
    h3 = plot(mean(VH, 2), zplot, 'b-', 'linewidth', 2);
    set(gca, 'ydir', 'reverse'); ylim([0 400]); xlim([3.8 5]);
    xlabel('V_{SH} (km/s)'); legend([h1 h2 h3], {'true (PA5)', 'start', 'posterior mean'}, 'location', 'southwest');
    title('Step 1: V_{SH} = V_{SV} \xi^{1/2}');
    subplot(1, 3, 3); hold on; box on;
    fill([periodsL; flipud(periodsL)], [s1_unc.cL_p05; flipud(s1_unc.cL_p95)], [0.80 0.88 1], 'edgecolor', 'none');
    fill([periodsL; flipud(periodsL)], [s1_unc.cL_p16; flipud(s1_unc.cL_p84)], [0.55 0.70 0.95], 'edgecolor', 'none');
    hd = errorbar(periodsL, cobsL, 2*cstdL, 'ko');
    hn = errorbar(periodsL + 0.05, cobsL, 2*s1_unc.noise_mult_love.median*cstdL, 'r.'); set(hn, 'linewidth', 1.5);
    hs = plot(periodsL, cstartL, 'g-', 'linewidth', 1.5); hp = plot(periodsL, cpreL, 'b-', 'linewidth', 1.5);
    ctL_ = s1_phv_locked(mdir, opt.trueid, 'L', periodsL);
    ht = plot(periodsL, ctL_, 'r-', 'linewidth', 1.5);
    xlabel('Period (s)'); ylabel('Love phase velocity (km/s)');
    legend([hd hn hs hp ht], {'data, assumed 2\sigma', ['posterior scaled 2\sigma (x' sprintf('%.2f', s1_unc.noise_mult_love.median) ')'], ...
        'start', 'posterior mean model (MINEOS)', 'true (PA5)'}, 'location', 'southeast');
    title({sprintf('Love data: %s', dlabelL), 'shaded: posterior predicted 5-95%, 16-84% (linearized)'}, 'interpreter', 'none');
    save_figure(fig, fullfile(od, 'step1_bayes_disp_love.png'), 110); if fig_close_mode, close(fig); end
end
if nX > 0                                           % ambient-noise Rayleigh sets: fit and the Vsv profile at 0-100 km
    fig = numbered_figure(3004, 'position', [50 50 700*(nX + 1) 650]);
    subplot(1, nX + 1, 1); hold on; box on;
    in2 = in & zplot <= 100;
    fill([s1_unc.vsv_p05(in2); flipud(s1_unc.vsv_p95(in2))], [zplot(in2); flipud(zplot(in2))], [0.80 0.88 1], 'edgecolor', 'none');
    fill([s1_unc.vsv_p16(in2); flipud(s1_unc.vsv_p84(in2))], [zplot(in2); flipud(zplot(in2))], [0.55 0.70 0.95], 'edgecolor', 'none');
    h1 = plot(cpt(card_true, 'vsv'), zplot, 'r-', 'linewidth', 2); h2 = plot(cpt(card_start, 'vsv'), zplot, 'g-', 'linewidth', 1.5);
    h3 = plot(vmean, zplot, 'b-', 'linewidth', 2); hh = [h1 h2 h3]; lh = {'true V_{SV}', 'start', 'posterior mean V_{SV}'};
    if dolove, hh(4) = plot(mean(VH, 2), zplot, 'b--', 'linewidth', 1.5); hh(5) = plot(cpt(card_true, 'vsh'), zplot, 'r--', 'linewidth', 1.5);
        lh = [lh, {'posterior mean V_{SH}', 'true V_{SH}'}]; end
    set(gca, 'ydir', 'reverse'); ylim([0 100]); xlim([4.2 5]);
    xlabel('Velocity (km/s)'); ylabel('Depth below seafloor (km)'); legend(hh, lh, 'location', 'southwest');
    title('Step 1: top 100 km (shaded: V_{SV} 5-95%, 16-84%)');
    for k = 1:nX
        X_ = rayleigh_an(k); P_ = X_.periods;
        subplot(1, nX + 1, 1 + k); hold on; box on;
        fill([P_; flipud(P_)], [X_.c_p05; flipud(X_.c_p95)], [0.80 0.88 1], 'edgecolor', 'none');
        fill([P_; flipud(P_)], [X_.c_p16; flipud(X_.c_p84)], [0.55 0.70 0.95], 'edgecolor', 'none');
        hd = errorbar(P_, X_.cobs, 2*X_.cstd, 'ko');
        hn = errorbar(P_ + 0.01*mean(P_), X_.cobs, 2*X_.noise_mult.median*X_.cstd, 'r.'); set(hn, 'linewidth', 1.5);
        hs = plot(P_, X_.cstart, 'g-', 'linewidth', 1.5); hp = plot(P_, X_.cpre, 'b-', 'linewidth', 1.5);
        ht = plot(P_, X_.ctrue, 'r-', 'linewidth', 1.5);
        xlabel('Period (s)'); ylabel(sprintf('Rayleigh branch-%d phase velocity (km/s)', X_.branch));
        legend([hd hn hs hp ht], {'data, assumed 2\sigma', ['posterior scaled 2\sigma (x' sprintf('%.2f', X_.noise_mult.median) ')'], ...
            'start', 'posterior mean model (MINEOS)', 'true (PA5)'}, 'location', 'southeast');
        title({sprintf('%s: %s', X_.name, X_.label), 'shaded: posterior predicted 5-95%, 16-84% (linearized)'}, 'interpreter', 'none');
    end
    save_figure(fig, fullfile(od, 'step1_bayes_disp_rayleigh_an.png'), 110); if fig_close_mode, close(fig); end
end
fprintf('step-1 model CARDS/%s.card, %s, figures in %s/\n', opt.s1_final, opt.s1_file, od);
