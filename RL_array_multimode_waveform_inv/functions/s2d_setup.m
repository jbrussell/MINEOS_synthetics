function D = s2d_setup(opt, P, cfg, Tdisp)
% D = s2d_setup(opt, P, cfg, Tdisp)
%
% Dispersion data sets of the joint dispersion + waveform inversion (step 2;
% disp_loglike_s2.m). Each set is one wave type and one mode branch with its
% own sampled error scale. Two sources, both optional:
%
%   opt.s2_disp = true : the step-1 fundamental-mode Rayleigh phase
%       velocities (opt.s1_file: periods, cobs, cstd). With
%       opt.s2_disp_outside = true (default) all of them are used, those
%       outside the step-2 dispersion nodes Tdisp through their own kernels
%       (below); false: only those inside Tdisp (the behaviour before
%       12/2026). Weight opt.s2_disp_weight, error-scale range
%       opt.s2_disp_range.
%   opt.s2_disp_sets : struct array (or cell of structs), one per data set:
%       wave    'love' | 'rayleigh'
%       branch  mode branch (0 = fundamental, 1 = first overtone, ...)
%       file    .mat (periods, c, cstd; km/s) or text file (period, c, cstd);
%               '' = synthetic: MINEOS phase velocities of the TRUE model
%               (opt.trueid) at periods, error cstd (fraction of c) and,
%               with noise = true (default), Gaussian noise of that std
%               (seed, default 1)
%       periods (s) for synthetic data;   cstd  (fraction) for synthetic data
%       weight  (default 1);   range  error-scale range (default [0.1 10])
%       kernels 'auto' (default) | 'own' | 'interp'
%       name    label (default e.g. 'love_b0')
%
% Predictions: 'interp' sets use the step-2 dispersion of the branch at the
% nodes Tdisp (cfg.lin), pchip-interpolated in log period; they need all
% periods inside Tdisp and branch < nm. 'own' sets have their own
% linearized MINEOS dispersion (field lin: kernels of that branch at the
% data periods about the reference card, same model nodes as cfg.lin),
% so they can lie anywhere, e.g. ambient-noise periods far shorter than the
% waveform band; 'auto' picks 'interp' when possible. The own kernels are
% recomputed when the reference changes (update_reference.m stores them in
% the prep file; apply_linearization.m / apply_reference.m install them,
% s2d_install.m).
%
% D(k): name, wave (1 Love, 2 Rayleigh), branch, T, c, sd (km/s), w,
% lrange, mode ('interp' | 'own'), lin (own), ctrue (MINEOS true-model
% phase velocities at T; NaN without a true model), src.
og = @(f, d) optget(opt, f, d);
D = struct('name', {}, 'wave', {}, 'branch', {}, 'T', {}, 'c', {}, 'sd', {}, 'w', {}, ...
           'lrange', {}, 'mode', {}, 'lin', {}, 'ctrue', {}, 'src', {}, 'group', {}, 'cref', {});
specs = {};
if og('s2_disp', false)
    S1 = load(og('s1_file', 'step1_result.mat'), 'periods', 'cobs', 'cstd');
    T_ = S1.periods(:); in_ = T_ >= min(Tdisp)*(1 - 1e-9) & T_ <= max(Tdisp)*(1 + 1e-9);
    if ~og('s2_disp_outside', true), keep = in_; else, keep = true(size(T_)); end
    if any(keep & in_)
        specs{end+1} = struct('name', 's1_rayleigh_b0', 'wave', 'rayleigh', 'branch', 0, 'T', T_(keep & in_), ...
            'c', S1.cobs(keep & in_), 'sd', S1.cstd(keep & in_), 'weight', og('s2_disp_weight', 1), ...
            'range', og('s2_disp_range', [0.1 10]), 'kernels', 'interp', 'src', og('s1_file', 'step1_result.mat'), ...
            'lam_group', 1);
    end
    if any(keep & ~in_)      % outside the step-2 nodes: own kernels, the same error scale as the rest
        specs{end+1} = struct('name', 's1_rayleigh_b0_out', 'wave', 'rayleigh', 'branch', 0, 'T', T_(keep & ~in_), ...
            'c', S1.cobs(keep & ~in_), 'sd', S1.cstd(keep & ~in_), 'weight', og('s2_disp_weight', 1), ...
            'range', og('s2_disp_range', [0.1 10]), 'kernels', 'own', 'src', og('s1_file', 'step1_result.mat'), ...
            'lam_group', 1);
    end
end
U = og('s2_disp_sets', []);
if isstruct(U), U = num2cell(U); end
for i = 1:numel(U)
    u = U{i}; gu = @(f, d) optget(u, f, d);
    wv = lower(gu('wave', 'rayleigh')); b = gu('branch', 0);
    sp = struct('name', gu('name', sprintf('%s_b%d', wv, b)), 'wave', wv, 'branch', b, ...
        'weight', gu('weight', 1), 'range', gu('range', [0.1 10]), 'kernels', gu('kernels', 'auto'), ...
        'lam_group', 1 + numel(specs) + 100*i);
    f = gu('file', '');
    if isempty(f)
        sp.T = gu('periods', []); sp.T = sp.T(:); sp.c = []; sp.sd = gu('cstd', 0.005);
        sp.noise = gu('noise', true); sp.seed = gu('seed', i); sp.src = 'synthetic';
    else
        if numel(f) > 4 && strcmpi(f(end-3:end), '.mat')
            X = load(f); sp.T = X.periods(:); sp.c = X.c(:); sp.sd = X.cstd(:);
        else
            X = load(f); sp.T = X(:, 1); sp.c = X(:, 2); sp.sd = X(:, 3);
        end
        sp.src = f;
    end
    specs{end+1} = sp;
end
if isempty(specs), return; end
% sets that share an error scale (the step-1 set split at the band edge): same group id
grp = cellfun(@(s) s.lam_group, specs); [~, ~, gid] = unique(grp);   % (ids ascend in the order of the specs)
nm = size(cfg.lin.cL, 2);
for i = 1:numel(specs)
    s = specs{i};
    [T, io] = sort(s.T(:));
    wave = 1 + strcmpi(s.wave, 'rayleigh'); TY = 'TS';
    inside = all(T >= min(Tdisp)*(1 - 1e-9) & T <= max(Tdisp)*(1 + 1e-9)) && s.branch < nm;
    switch lower(s.kernels)
        case 'interp'
            if ~inside, error('s2d_setup: set %s: kernels ''interp'' needs periods inside %.1f-%.1f s and branch < %d', s.name, min(Tdisp), max(Tdisp), nm); end
            mode = 'interp';
        case 'own', mode = 'own';
        otherwise, mode = 'interp'; if ~inside, mode = 'own'; end
    end
    % true-model phase velocities at the data periods (synthetic data; Ltrue)
    ctrue = NaN(size(T));
    if ~isempty(P.trueid)
        o = s2d_mineos(P, P.trueid, TY(wave), s.branch, T, false);
        ctrue = o.c;
    end
    if strcmp(s.src, 'synthetic')
        if all(isnan(ctrue)), error('s2d_setup: set %s: synthetic data need a true model (opt.trueid)', s.name); end
        c = ctrue; sd = s.sd * c;
        if s.noise, rs_ = rng; rng(s.seed); c = c + sd .* randn(size(c)); rng(rs_); end
    else
        c = s.c(io); sd = s.sd(io);
    end
    d = struct('name', s.name, 'wave', wave, 'branch', s.branch, 'T', T, 'c', c(:), 'sd', sd(:), ...
        'w', s.weight, 'lrange', s.range, 'mode', mode, 'lin', [], 'ctrue', ctrue(:), 'src', s.src, ...
        'group', gid(i), 'cref', []);
    D(end+1) = d; %#ok<AGROW>
end
D = s2d_install(D, cfg, P);
for k = 1:numel(D)          % phase velocities of the setup reference (step 1) at the data periods (plots)
    if strcmp(D(k).mode, 'own')
        if D(k).wave == 1, D(k).cref = D(k).lin.cL(:, 1); else, D(k).cref = D(k).lin.cR(:, 1); end
    else
        if D(k).wave == 1, C = cfg.lin.cL; else, C = cfg.lin.cR; end
        D(k).cref = interp1(log(Tdisp(:)), C(:, D(k).branch + 1), log(D(k).T(:)), 'pchip');
    end
end
for k = 1:numel(D)
    fprintf('dispersion data %d (%s): %s branch %d, %d periods %.1f-%.1f s, %s kernels, weight %g, error scale group %d (%s)\n', ...
        k, D(k).name, ifelse_(D(k).wave == 1, 'Love', 'Rayleigh'), D(k).branch, numel(D(k).T), min(D(k).T), max(D(k).T), ...
        D(k).mode, D(k).w, D(k).group, D(k).src);
end
end

function v = ifelse_(c, a, b)
if c, v = a; else, v = b; end
end
