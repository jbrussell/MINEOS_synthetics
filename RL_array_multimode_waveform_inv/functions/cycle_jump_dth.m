function [lr, L, G, xh, njump] = cycle_jump_dth(ev, Cf, lr, L, G, xh, cfg, sig, rho, mc, nm)
% [lr, L, G, xh, njump] = cycle_jump_dth(ev, Cf, lr, L, G, xh, cfg, sig, rho, mc, nm)
%
% Joint cycle-skip / arrival-angle check of one record's nuisance
% linearization point (run_pt_LR.m every mc.jumpd_every burn-in iterations;
% opt.jumpd_every, 0 = off). An extension of cycle_jump.m for records whose
% tau_n(w) and dth_n(w) have locked onto a wrong pair: a time shift off by a
% cycle over part of the band can be partly compensated by a wrong arrival
% angle (a phase gradient across the array), and neither can be undone alone
% by the Gauss-Newton relinearization, whose dth steps are limited to
% mc.max_dth and which only follows the local slope.
%
% For every branch n with data, tries each combination of
%   tau change : none; +- one cycle at the short periods (T(w) r(w), r = 0 at
%                the longest and 1 at the shortest period, linear in log f, as
%                in cycle_jump.m); +- one cycle at the long periods (T(w) (1 - r(w)))
%   dth start  : the current posterior mean (Gauss-Newton adjusts it); the
%                posterior mean of the fundamental branch (n = 1) of the same
%                record (overtones only: the arrival angle of a mode is mostly
%                the path's, and the fundamental's is the best resolved); the
%                prior mean (zero)
% (the unchanged pair excluded), each followed by mc.jumpd_ngn Gauss-Newton
% steps of all nuisance parameters of the record (nuis_relin), and keeps the
% best candidate if it raises the record's log-likelihood by more than
% mc.jump_tol. Branches are treated one after the other (greedy). Like
% cycle_jump.m this is a burn-in device (deterministic, not a reversible
% move), so it is not used after the burn-in.
%
% lr, L, G, xh : current linearization point, log-likelihood, operator and
%                posterior mean of the record (as from nuis_relin)
% njump        : number of accepted changes
f = cfg.w(:)/(2*pi); T = 1./f;
r = (log(f) - log(min(f))) / (log(max(f)) - log(min(f)));
Kt = size(lr.tau0, 2); Ka = size(lr.dth0, 2); K = size(cfg.Phi, 2);
Ps = cfg.Psit(:, 1:Kt);
dcs = (Ps \ (T .* r)).';                        % one cycle at the short periods (1 x Kt)
dcl = (Ps \ (T .* (1 - r))).';                  % one cycle at the long periods
dtau = [zeros(1, Kt); dcs; -dcs; dcl; -dcl];
tol = 0; if isfield(mc, 'jump_tol'), tol = mc.jump_tol; end
ngn = 2; if isfield(mc, 'jumpd_ngn') && ~isempty(mc.jumpd_ngn), ngn = mc.jumpd_ngn; end
njump = 0;
for n = 1:nm
    if all(isnan(ev.cref(:, n))), continue; end
    [~, ~, ~, ith] = spec_layout(lr, nm, K, Ka, mc.sb, mc.taup, mc.dthp);
    dthm = lr.dth0 + reshape(xh(ith), size(ith));      % current posterior means (nm x Ka)
    dst = {dthm(n, :), zeros(1, Ka)};
    if n > 1 && ~all(isnan(ev.cref(:, 1))), dst{end+1} = dthm(1, :); end
    best = []; Lb = L + tol;
    for a = 1:size(dtau, 1)
        for b = 1:numel(dst)
            if a == 1 && b == 1, continue; end         % unchanged
            lt = lr; lt.tau0(n, :) = lt.tau0(n, :) + dtau(a, :); lt.dth0(n, :) = dst{b};
            for g = 1:ngn, lt = nuis_relin(ev, Cf, lt, cfg, sig, rho, mc, nm, true); end
            [~, Lt, Gt, xt] = nuis_relin(ev, Cf, lt, cfg, sig, rho, mc, nm, false);
            if Lt > Lb, best = {lt, Gt, xt}; Lb = Lt; end
        end
    end
    if ~isempty(best)
        lr = best{1}; L = Lb; G = best{2}; xh = best{3}; njump = njump + 1;
    end
end
end
