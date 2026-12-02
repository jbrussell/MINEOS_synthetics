function n = s2d_ngroups(cfg)
% number of error-scale groups of the step-2 dispersion data (cfg.s2d)
n = 0;
if isfield(cfg, 's2d') && ~isempty(cfg.s2d), n = max([cfg.s2d.group]); end
end
