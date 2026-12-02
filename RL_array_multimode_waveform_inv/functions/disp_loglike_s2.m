function [L, Lk] = disp_loglike_s2(S, cfg, lam)
% [L, Lk] = disp_loglike_s2(S, cfg, lam)
%
% Log-likelihood of the step-2 dispersion data sets cfg.s2d (s2d_setup.m:
% Love and/or Rayleigh phase velocities of any branch, inside or outside the
% waveform band; opt.s2_disp, opt.s2_disp_sets) for a step-2 state, added
% to the waveform log-likelihood (joint dispersion + waveform inversion):
%
%   L = sum_k w_k sum_i [ -log(lam_g(k) sd_ki) - 1/2 ((c_ki(m) - cobs_ki)/(lam_g(k) sd_ki))^2 ]
%
% c_ki(m): the state's predictions S.Cx{k} (s2d_predict.m, lr_common
% 'disp'); sd the data errors; lam [1 x ngroups] the sampled error scales
% (one per group: cfg.s2d(k).group; log-uniform hyperprior on lrange);
% w the weights (< 1 down-weights a set, e.g. measured from the same
% seismograms as the waveforms). A scalar lam is used for every group.
% S may also be a struct with CL, CR only (Cx computed by interpolation /
% from ctrue is NOT possible for 'own' sets: use s2d_true_state.m).
% Lk: per-set values. Without cfg.s2d: L = 0.
L = 0; Lk = [];
if ~isfield(cfg, 's2d') || isempty(cfg.s2d), return; end
D = cfg.s2d;
if ~isfield(S, 'Cx') || numel(S.Cx) < numel(D)
    if any(strcmp({D.mode}, 'own')), error('disp_loglike_s2: S.Cx missing (own-kernel sets need s2d_predict / s2d_true_state)'); end
    S.Cx = s2d_predict(cfg, S.CL, S.CR, [], [], [], 'both');
end
Lk = zeros(1, numel(D));
for k = 1:numel(D)
    g = min(D(k).group, numel(lam)); if isscalar(lam), g = 1; end
    sd = lam(g) * D(k).sd(:);
    r = (S.Cx{k}(:) - D(k).c(:)) ./ sd;
    Lk(k) = D(k).w * (-sum(log(sd)) - 0.5*sum(r.^2));
end
L = sum(Lk);
end
