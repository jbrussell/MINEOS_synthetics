function L = band_L(rec, Cf, lin, cfg, sig, rho, mc, nm, LP, ngn)
% Log-likelihood of all records on low-passed data (LP on the FFT grid; data and
% operator filtered as nuis_relin_band.m), after ngn Gauss-Newton steps of the
% nuisance point on the same low-passed data, from lin
K = size(cfg.Phi, 2); Ka = size(cfg.Psi, 2); Nst = size(cfg.xy, 1);
L = 0;
for r = 1:numel(rec)
    ev = rec(r); lr = lin{r}; C = Cf{ev.wave};
    for it = 1:ngn, lr = nuis_relin_band(ev, C, lr, cfg, sig, rho, mc, nm, LP); end
    G = event_G_spec(ev, C, lr, cfg, sig(2*ev.wave-1:2*ev.wave), mc.sb);
    G = filt_(G, ev.idx, cfg.N, Nst, LP); d = filt_(ev.d, ev.idx, cfg.N, Nst, LP);
    [mu, sb2] = spec_layout(lr, nm, K, Ka, mc.sb, mc.taup, mc.dthp);
    Lr = event_loglike_ar(d, G, ev.wt, ev.first, sig, rho, mu, sb2, rec_nlev(ev), rec_W(ev), rec_wld(ev));
    L = L + Lr;
end
end
function Y = filt_(X, idx, N, Nst, LP)
Y = zeros(size(X)); Z = zeros(N, Nst);
for c = 1:size(X, 2)
    Z(:) = 0; Z(idx) = X(:, c); Wt = real(ifft(fft(Z) .* LP)); Y(:, c) = Wt(idx);
end
end
