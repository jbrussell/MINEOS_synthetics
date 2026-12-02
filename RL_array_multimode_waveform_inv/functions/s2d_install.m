function D = s2d_install(D, cfg, P)
% D = s2d_install(D, cfg, P)
%
% (Re)build the own linearized dispersion (field lin) of the 'own' sets of
% the step-2 dispersion data D (s2d_setup.m) about the reference card of the
% prep structure P, on the model nodes of cfg (zw, zmin, zmax). Uses the
% kernels stored in P.s2d_K (update_reference.m) when they match the set
% (wave, branch, periods); otherwise runs MINEOS for CARDS/<P.refid>.card
% (s2d_mineos.m). D unchanged when it has no 'own' sets.
if isempty(D), return; end
TY = 'TS';
for k = 1:numel(D)
    if ~strcmp(D(k).mode, 'own'), continue; end
    o = [];
    if isfield(P, 's2d_K')
        for j = 1:numel(P.s2d_K)
            q = P.s2d_K{j};
            if q.wave == D(k).wave && q.branch == D(k).branch && numel(q.T) == numel(D(k).T) && max(abs(q.T(:) - D(k).T(:))) < 1e-6
                o = q; break
            end
        end
    end
    if isempty(o)
        o = s2d_mineos(P, P.refid, TY(D(k).wave), D(k).branch, D(k).T, true);
    end
    if any(~isfinite(o.c)), error('s2d_install: set %s: the branch does not exist at some periods of the reference', D(k).name); end
    D(k).lin = mineos_lin_setup(P.card_ref, {o.K}, {o.K}, o.c(:), o.c(:), cfg.zw, cfg.zmin, cfg.zmax);
    if numel(D(k).lin.z) ~= numel(cfg.lin.z) || max(abs(D(k).lin.z - cfg.lin.z)) > 1e-6
        error('s2d_install: set %s: model nodes differ from cfg.lin', D(k).name);
    end
end
end
