function [rec, cfg] = apply_band_lp(rec, cfg, Tc)
% [rec, cfg] = apply_band_lp(rec, cfg, Tc)
%
% Frequency continuation of the burn-in (D3 opt.fcont_burn): restrict the
% waveform likelihood to periods longer than Tc (s) by a zero-phase low-pass
% (cos^2 taper from fc = 1/Tc to 1.3 fc, as spec_refine.m) applied to the
% windowed data here (rec(r).d, once) and to the operator G in nuis_relin.m
% (cfg.LP). Tc = 0 or empty: full band (cfg.LP = [], rec unchanged).
% The noise model (sig, rho) is sampled, so it adapts to the filtered residuals.
cfg.LP = [];
if isempty(Tc) || Tc <= 0, return; end
fk = min((0:cfg.N-1)', cfg.N - (0:cfg.N-1)') / (cfg.N*cfg.dt);   % FFT frequency grid
fc = 1/Tc;
cfg.LP = cos(min(max((fk - fc)/(0.3*fc), 0), 1)*pi/2).^2;
Nst = size(cfg.xy, 1);
for r = 1:numel(rec)
    rec(r).d = lp_filter(rec(r).d, rec(r).idx, cfg.N, Nst, cfg.LP);
end
end
