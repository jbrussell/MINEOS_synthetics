function varargout = joint_move(action, varargin)
% JOINT_MOVE  Learned joint Vsv + xi move of the PT sampler (run_pt_LR.m,
% opt.p_joint > 0).
%
% Motivation (results/ridge_offline_nomelt2g_x03_taudj_sx): the xi trade-off
% ridge between shallow and deep depths is nearly flat only when Vsv changes
% with xi; with Vsv fixed a step of 0.01 along it costs hundreds to thousands
% of log-likelihood units. One-point moves and the xi-only block moves
% (lr_common move 5) therefore cannot travel along it.
%
% A move changes the Vsv and xi control values (interior points and the free
% top end) together by a profile perturbation d(z) evaluated at their depths;
% node depths, numbers and the fixed bottom values do not change. d is a
% multiple a of one of a set of learned directions E(:, j) (j uniform),
%   a ~ N(0, (step sqrt(lam_j) T^0.25)^2),
% with the directions on mc.joint_ng depths zg between the Moho (cfg.zmin)
% and cfg.zmax in scaled units p = [Vsv(zg) / step_vs; xi(zg) / step_xi].
% The directions come from one or both of (mc.joint_mode):
%  'cov'  : the covariance of the recent states (last mc.joint_win states per
%           pooled temperature, from iteration mc.joint_start on), recomputed
%           every mc.joint_every iterations; its mc.joint_J leading
%           eigenvectors (eigenvalue lam). The states are those of the T = 1
%           chain, or with mc.joint_nT > 1 those of the mc.joint_nT coolest
%           temperatures pooled (the hotter chains wander further and see more
%           of a ridge; their spread is wider, which the step adaptation
%           absorbs).
%  'hess' : the local trade-off worked out by the sampler: a finite-difference
%           Hessian H of the log-posterior (log-likelihood at the state's
%           nuisance linearization points + log-prior, i.e. exactly what a
%           structural move is accepted on) of the current T = 1 state in a
%           reduced basis: mc.joint_hess_nb linear hat functions of depth from
%           zmin to zmax, for Vsv and for xi (2 nb coefficients, steps
%           mc.joint_hess_h = [Vsv km/s, xi], each shrunk until its second
%           difference is at most mc.joint_hess_dL, default 50, log units);
%           central differences, about 1 + 2n + 2n(n-1) evaluations for n = 2nb
%           (about 200 for nb = 5), at iteration mc.joint_hess_start and every
%           mc.joint_hess_every iterations after it. The eigenvectors of -H
%           are used, each with its Laplace variance 1/mu: the flat directions
%           (the joint Vsv-xi ridge) get long steps, the stiff ones short
%           steps. Null directions (mu <= 1e-9 max(mu): no effect on the
%           control points, e.g. a depth range without nodes, or directions
%           along which the state is not at a maximum) are left out.
%  'both' : the union of the two sets.
% Widths are capped (mc.joint_wcap, default 0.1): no proposal standard deviation along a direction
% exceeds that fraction of the amplitude at which the direction spans the prior range (Vsv vsmax - vsmin,
% xi ximax - ximin); the Laplace widths of the 'hess' directions are capped the same way when learned.
% The step is adapted at every update (every mc.joint_every iterations)
% toward an acceptance of mc.joint_acc (T = 1 acceptance since the previous
% update), separately for the 'cov' and the 'hess' directions (jc.step =
% [cov, hess]): their scales differ by orders of magnitude, and with one
% common step the always-accepted short 'hess' moves would drive the step up
% until every 'cov' move is rejected. Learning and adaptation run only in the burn-in (pt.jump_last,
% default pt.burn); then everything is FROZEN, so the sampling-phase proposal
% is fixed and symmetric (a and -a equally likely, nodes fixed): no proposal
% ratio. The learned state (jc) is carried in info.jc and in the final states
% (S{k}.jc), so a run continued from them (D3 burn-in -> reference update ->
% sampling) uses the frozen move. Everything is learned within the run, from
% its own states and likelihood.
%
%   jc = joint_move('init', cfg, mc, nT)            nT: number of pooled temperatures
%   jc = joint_move('add', jc, states, cfg, mc, it) record states (cell) for 'cov'
%   jc = joint_move('update', jc, mc, it)           recompute 'cov' directions, adapt the step
%   [jc, nev] = joint_move('hess', jc, s, Lfun, cfg, mc, it)   'hess' directions at state s;
%                                                   Lfun(m) = log-posterior of model m
%   jc = joint_move('compat', jc)                  update a jc saved by an older version
%   [m, ok, g] = joint_move('propose', m, jc, cfg, mc, T)   g: direction set used (1 cov, 2 hess)
switch action
    case 'init'
        [cfg, mc, nT] = varargin{:};
        ng = mc.joint_ng;
        jc.mode = mc.joint_mode; jc.nT = nT;
        jc.zg = linspace(cfg.zmin, cfg.zmax - 1e-6, ng)';
        jc.scale = [mc.step_vs; mc.step_xi];
        jc.buf = NaN(2*ng, mc.joint_win*nT); jc.nbuf = 0; jc.ibuf = 0;
        jc.Ec = []; jc.lc = []; jc.Eh = []; jc.lh = []; jc.E = []; jc.lam = []; jc.src = [];
        jc.H = []; jc.Bz = []; jc.hdir = [];
        jc.step = mc.joint_step * [1 1];                   % [cov, hess]
        jc.ntry = [0 0]; jc.nacc = [0 0]; jc.wtry = [0 0]; jc.wacc = [0 0];
        jc.hist = zeros(0, 8);      % [it, nbuf, lam1, lam2, step cov, step hess, window acceptance cov, hess]
        jc.hhist = zeros(0, 5);     % [it, evaluations, mu_min, mu_max, log-posterior at the state] ('hess')
        jc.csnap = struct('it', {}, 'Ec', {}, 'lc', {}, 'nbuf', {});   % every 'cov' decomposition (diagnostics)
        jc.hsnap = struct('it', {}, 'H', {}, 'mu', {}, 'U', {}, 'Eh', {}, 'lh', {}, 'h', {}, 'f0', {});   % every Hessian
        jc.frozen = false; jc.ncap = 0;
        varargout = {jc};
    case 'add'
        [jc, states, cfg, mc, it] = varargin{:};
        if it >= mc.joint_start
            for i = 1:numel(states)
                pr = lr_common('profiles', states{i}, jc.zg, cfg);
                jc.ibuf = mod(jc.ibuf, size(jc.buf, 2)) + 1;
                jc.buf(:, jc.ibuf) = [pr(:, 1) / jc.scale(1); pr(:, 3) / jc.scale(2)];
                jc.nbuf = min(jc.nbuf + 1, size(jc.buf, 2));
            end
        end
        varargout = {jc};
    case 'update'
        [jc, mc, it] = varargin{:};
        if any(strcmp(jc.mode, {'cov', 'both'})) && jc.nbuf >= mc.joint_nmin
            B = jc.buf(:, 1:jc.nbuf); B = B - mean(B, 2);
            C = (B * B') / (jc.nbuf - 1);
            [V, D] = eig((C + C')/2); [lam, o] = sort(diag(D), 'descend');
            J = min(mc.joint_J, numel(lam));
            jc.Ec = V(:, o(1:J)); jc.lc = max(lam(1:J), eps);
        end
        ra = [NaN NaN];
        for g = 1:2
            if jc.wtry(g) >= 10
                ra(g) = jc.wacc(g) / jc.wtry(g);
                jc.step(g) = min(max(jc.step(g) * exp(2*(ra(g) - mc.joint_acc)), 1e-3), 1e3);
            end
        end
        jc.wtry = [0 0]; jc.wacc = [0 0];
        jc = local_combine(jc);
        l1 = NaN; l2 = NaN; if ~isempty(jc.lc), l1 = jc.lc(1); l2 = jc.lc(min(2, end)); end
        jc.hist(end+1, :) = [it, jc.nbuf, l1, l2, jc.step, ra];
        if ~isfield(jc, 'csnap'), jc.csnap = struct('it', {}, 'Ec', {}, 'lc', {}, 'nbuf', {}); end
        if ~isempty(jc.Ec), jc.csnap(end+1) = struct('it', it, 'Ec', jc.Ec, 'lc', jc.lc, 'nbuf', jc.nbuf); end   % (diagnostics)
        varargout = {jc};
    case 'hess'
        [jc, s, Lfun, cfg, mc, it] = varargin{:};
        nb = mc.joint_hess_nb; n = 2*nb; ng = numel(jc.zg);
        zb = linspace(cfg.zmin, cfg.zmax, nb)';
        Bz = interp1(zb, eye(nb), jc.zg);                  % hat functions on zg (ng x nb)
        h = [mc.joint_hess_h(1)*ones(nb, 1); mc.joint_hess_h(2)*ones(nb, 1)];
        shiftm = @(c) local_apply(s.m, [Bz*c(1:nb) / jc.scale(1); Bz*c(nb+1:end) / jc.scale(2)], jc, cfg);
        % central differences; each step is first shrunk until its own second
        % difference stays in the quadratic range (|dL| <= mc.joint_hess_dL), since
        % the curvatures differ by orders of magnitude between directions
        f0 = Lfun(s.m); nev = 1; okH = isfinite(f0); ev = @(c) Lfun(shiftm(c));
        e_ = @(i) full(sparse(i, 1, 1, n, 1));
        dLmax = 50; if isfield(mc, 'joint_hess_dL') && ~isempty(mc.joint_hess_dL), dLmax = mc.joint_hess_dL; end
        fp = zeros(n, 1); fm = fp;
        for i = 1:n
            for tr = 1:6
                fp(i) = ev(h(i)*e_(i)); fm(i) = ev(-h(i)*e_(i)); nev = nev + 2;
                d2 = abs(fp(i) - 2*f0 + fm(i));
                if ~(isfinite(d2) && d2 > 2*dLmax), break; end
                h(i) = h(i) * sqrt(dLmax / d2);
            end
        end
        H = zeros(n);
        for i = 1:n
            H(i, i) = (fp(i) - 2*f0 + fm(i)) / h(i)^2;
            for j = i+1:n
                fpp = ev(h(i)*e_(i) + h(j)*e_(j)); fpm = ev(h(i)*e_(i) - h(j)*e_(j));
                fmp = ev(-h(i)*e_(i) + h(j)*e_(j)); fmm = ev(-h(i)*e_(i) - h(j)*e_(j)); nev = nev + 4;
                H(i, j) = (fpp - fpm - fmp + fmm) / (4*h(i)*h(j)); H(j, i) = H(i, j);
            end
        end
        okH = okH && all(isfinite(H(:)));
        if okH
            A = -(H + H.')/2; [U, M] = eig(A); mu = diag(M);
            keep = mu > 1e-9*max(mu);                         % drop null directions (no effect on the control
            U = U(:, keep); mu = mu(keep);                    % points, e.g. a depth without nodes) and directions
                                                              % along which the state is not at a maximum
            G = [Bz*U(1:nb, :) / jc.scale(1); Bz*U(nb+1:end, :) / jc.scale(2)];   % directions on zg, scaled units
            gn = sqrt(sum(G.^2, 1)).';
            % a unit step t along U (coefficient units) changes the log-posterior by -mu t^2/2 and
            % moves the profile by t G (scaled units, norm t gn): along the unit direction G/gn the
            % amplitude a = t gn has the Laplace variance gn^2/mu
            jc.Eh = G ./ gn.'; jc.lh = gn.^2 ./ mu;
            % cap each width at mc.joint_wcap of the amplitude at which the direction spans the prior range
            % (directions barely above the null cut, e.g. a Hessian taken far from the maximum, otherwise get
            % widths of hundreds of scaled units: proposals far outside the prior bounds, always rejected)
            wc = local_wcap(mc) * local_amax(jc.Eh, jc, mc); jc.ncap = sum(jc.lh > wc.^2); jc.lh = min(jc.lh, wc.^2);
            [~, o] = sort(jc.lh, 'descend'); jc.Eh = jc.Eh(:, o); jc.lh = jc.lh(o);
            jc.H = H; jc.Bz = Bz; jc.hdir = U(:, o); jc.hstep = h;
            jc = local_combine(jc);
            jc.hhist(end+1, :) = [it, nev, min(mu), max(mu), f0];
            if ~isfield(jc, 'hsnap'), jc.hsnap = struct('it', {}, 'H', {}, 'mu', {}, 'U', {}, 'Eh', {}, 'lh', {}, 'h', {}, 'f0', {}); end
            jc.hsnap(end+1) = struct('it', it, 'H', H, 'mu', mu(o), 'U', U(:, o), 'Eh', jc.Eh, 'lh', jc.lh, 'h', h, 'f0', f0);   % (diagnostics)
        else
            jc.hhist(end+1, :) = [it, nev, NaN, NaN, f0];
        end
        varargout = {jc, nev};
    case 'compat'                       % a jc saved with one common step (before the per-set steps)
        jc = varargin{1};
        if numel(jc.step) == 1
            jc.step = jc.step * [1 1]; jc.ntry = [jc.ntry 0]; jc.nacc = [jc.nacc 0]; jc.wtry = [0 0]; jc.wacc = [0 0];
            jc.hist = [jc.hist(:, 1:5), jc.hist(:, 5), jc.hist(:, 6), NaN(size(jc.hist, 1), 1)];
        end
        if ~isfield(jc, 'ncap'), jc.ncap = 0; end
        jc = local_combine(jc);
        varargout = {jc};
    case 'propose'
        [m, jc, cfg, mc, T] = varargin{:};
        j = randi(numel(jc.lam)); g = jc.src(j);
        sd = jc.step(g) * sqrt(jc.lam(j)) * T^0.25;
        sd = min(sd, local_wcap(mc) * local_amax(jc.E(:, j), jc, mc));   % never beyond joint_wcap of the prior range
        a = sd * randn;
        [m, ok] = local_apply(m, a * jc.E(:, j), jc, cfg, mc);
        varargout = {m, ok, g};
end
end

function [m, ok] = local_apply(m, d, jc, cfg, mc)
% add the profile perturbation d (scaled units on jc.zg) to the control values
ng = numel(jc.zg);
dv = d(1:ng) * jc.scale(1); dx = d(ng+1:end) * jc.scale(2);
f = @(dd, z) interp1(jc.zg, dd, min(max(z, jc.zg(1)), jc.zg(end)));
m.V.ev(1) = m.V.ev(1) + f(dv, cfg.zmin);
if ~isempty(m.V.zc), m.V.vc = m.V.vc + f(dv, m.V.zc); end
m.X.ev(1) = m.X.ev(1) + f(dx, cfg.zmin);
if ~isempty(m.X.zc), m.X.vc = m.X.vc + f(dx, m.X.zc); end
ok = true;
if nargin > 4
    vv = [m.V.ev(1); m.V.vc(:)]; xx = [m.X.ev(1); m.X.vc(:)];
    ok = all(vv > mc.vsmin) && all(vv < mc.vsmax) && all(xx > mc.ximin) && all(xx < mc.ximax);
end
end

function jc = local_combine(jc)
% the directions used by the proposal: 'cov', 'hess' or both
E = zeros(size(jc.buf, 1), 0); lam = zeros(0, 1); src = zeros(0, 1);
if any(strcmp(jc.mode, {'cov', 'both'})) && ~isempty(jc.Ec), E = [E, jc.Ec]; lam = [lam; jc.lc]; src = [src; ones(numel(jc.lc), 1)]; end
if any(strcmp(jc.mode, {'hess', 'both'})) && ~isempty(jc.Eh), E = [E, jc.Eh]; lam = [lam; jc.lh]; src = [src; 2*ones(numel(jc.lh), 1)]; end
jc.E = E; jc.lam = lam; jc.src = src;
end

function c = local_wcap(mc)
% width cap as a fraction of the prior range (mc.joint_wcap; default 0.1; Inf = off)
c = 0.1; if isfield(mc, 'joint_wcap') && ~isempty(mc.joint_wcap), c = mc.joint_wcap; end
end

function a = local_amax(E, jc, mc)
% per direction (unit columns of E, scaled units): the amplitude at which the largest Vsv or xi change
% equals the width of the uniform prior (vsmax - vsmin, ximax - ximin)
ng = numel(jc.zg);
av = (mc.vsmax - mc.vsmin) ./ max(max(abs(E(1:ng, :)), [], 1) * jc.scale(1), eps);
ax = (mc.ximax - mc.ximin) ./ max(max(abs(E(ng+1:end, :)), [], 1) * jc.scale(2), eps);
a = min(av, ax).';
end
