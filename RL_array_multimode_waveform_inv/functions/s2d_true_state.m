function S = s2d_true_state(cfg, CtrueL, CtrueR)
% S = s2d_true_state(cfg, CtrueL, CtrueR)
%
% State-like struct of the TRUE model for disp_loglike_s2.m: CL, CR (MINEOS
% true phase velocities at the nodes) and Cx = the exact MINEOS true-model
% phase velocities of each dispersion data set (cfg.s2d(k).ctrue), as the
% true dispersion enters log L(true) of the waveforms.
S = struct('CL', CtrueL, 'CR', CtrueR);
S.Cx = {};
if isfield(cfg, 's2d'), S.Cx = arrayfun(@(d) d.ctrue(:), cfg.s2d, 'uniformoutput', false); end
end
