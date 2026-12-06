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
% The move learns the joint covariance of the T = 1 Vsv and xi profiles
% during the burn-in and proposes along its leading eigenvectors:
%   p = [Vsv(zg) / step_vs; xi(zg) / step_xi]   on mc.joint_ng depths zg
%       between the Moho (cfg.zmin) and cfg.zmax (scaled so one unit is one
%       ordinary value step of each profile)
%   C = covariance of the last mc.joint_win T = 1 states (from iteration
%       mc.joint_start on), recomputed every mc.joint_every iterations
%   proposal: d = a e_j, j uniform over the mc.joint_J leading eigenvectors
%       e_j of C (eigenvalue lam_j), a ~ N(0, (step sqrt(lam_j) T^0.25)^2);
%       the Vsv and xi control values (interior points and the free top end)
%       change by d interpolated at their depths. Node depths, numbers and the
%       fixed bottom values do not change.
%   step: adapted at every update toward an acceptance of mc.joint_acc
%       (T = 1 acceptance since the previous update).
% Learning and adaptation run only up to the end of the burn-in (pt.jump_last,
% default pt.burn); after that the eigenvectors, eigenvalues and step are
% FROZEN, so the sampling-phase proposal is fixed and symmetric (a and -a are
% equally likely, nodes fixed): no proposal ratio. The learned state (jc) is
% carried in info.jc and in the final states (S{k}.jc), so a run continued
% from them (D3 burn-in -> reference update -> sampling) uses the frozen move.
%
%   jc = joint_move('init', cfg, mc)
%   jc = joint_move('learn', jc, s, cfg, mc, it, adapt)    after each iteration (T = 1 state s)
%   [m, ok] = joint_move('propose', m, jc, cfg, mc, T)
%   [nt, na] = deal(jc.ntry, jc.nacc) : counters (T = 1)
switch action
    case 'init'
        [cfg, mc] = varargin{:};
        ng = mc.joint_ng;
        jc.zg = linspace(cfg.zmin, cfg.zmax - 1e-6, ng)';
        jc.scale = [mc.step_vs; mc.step_xi];
        jc.buf = NaN(2*ng, mc.joint_win); jc.nbuf = 0; jc.ibuf = 0;
        jc.E = []; jc.lam = []; jc.step = mc.joint_step;
        jc.ntry = 0; jc.nacc = 0; jc.wtry = 0; jc.wacc = 0;
        jc.hist = zeros(0, 6);      % [it, nbuf, lam1, lam2, step, window acceptance]
        jc.frozen = false;
        varargout = {jc};
    case 'learn'
        [jc, s, cfg, mc, it, adapt] = varargin{:};
        if ~adapt
            jc.frozen = ~isempty(jc.E); varargout = {jc}; return
        end
        if it >= mc.joint_start
            pr = lr_common('profiles', s, jc.zg, cfg);
            p = [pr(:, 1) / jc.scale(1); pr(:, 3) / jc.scale(2)];
            jc.ibuf = mod(jc.ibuf, size(jc.buf, 2)) + 1; jc.buf(:, jc.ibuf) = p;
            jc.nbuf = min(jc.nbuf + 1, size(jc.buf, 2));
        end
        if mod(it, mc.joint_every) == 0 && jc.nbuf >= mc.joint_nmin
            B = jc.buf(:, 1:jc.nbuf); B = B - mean(B, 2);
            C = (B * B') / (jc.nbuf - 1);
            [V, D] = eig((C + C')/2); [lam, o] = sort(diag(D), 'descend');
            J = min(mc.joint_J, numel(lam));
            jc.E = V(:, o(1:J)); jc.lam = max(lam(1:J), eps);
            ra = NaN;
            if jc.wtry >= 10
                ra = jc.wacc / jc.wtry;
                jc.step = jc.step * exp(2*(ra - mc.joint_acc));   % Robbins-Monro-like scale adaptation
                jc.step = min(max(jc.step, 1e-3), 10);
            end
            jc.wtry = 0; jc.wacc = 0;
            jc.hist(end+1, :) = [it, jc.nbuf, jc.lam(1), jc.lam(min(2, J)), jc.step, ra];
        end
        varargout = {jc};
    case 'propose'
        [m, jc, cfg, mc, T] = varargin{:};
        ng = numel(jc.zg); j = randi(numel(jc.lam));
        a = jc.step * sqrt(jc.lam(j)) * T^0.25 * randn;
        d = a * jc.E(:, j);
        dv = d(1:ng) * jc.scale(1); dx = d(ng+1:end) * jc.scale(2);
        f = @(dd, z) interp1(jc.zg, dd, min(max(z, jc.zg(1)), jc.zg(end)));
        m.V.ev(1) = m.V.ev(1) + f(dv, cfg.zmin);
        if ~isempty(m.V.zc), m.V.vc = m.V.vc + f(dv, m.V.zc); end
        m.X.ev(1) = m.X.ev(1) + f(dx, cfg.zmin);
        if ~isempty(m.X.zc), m.X.vc = m.X.vc + f(dx, m.X.zc); end
        vv = [m.V.ev(1); m.V.vc(:)]; xx = [m.X.ev(1); m.X.vc(:)];
        ok = all(vv > mc.vsmin) && all(vv < mc.vsmax) && all(xx > mc.ximin) && all(xx < mc.ximax);
        varargout = {m, ok};
end
end
