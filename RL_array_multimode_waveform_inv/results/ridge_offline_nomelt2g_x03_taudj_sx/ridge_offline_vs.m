% Offline ridge test with Vsv re-fitted (profile likelihood along the xi ridge).
% As ridge_offline.m, but at each xi shift the Vsv control values (top end value
% and interior points; node depths and the bottom end fixed) are re-optimized
% (fminsearch on log L, nuisance linearization held at the end state's, warm
% start from the neighbouring shift); then the nuisance is re-fitted (5 GN
% updates) at the optimum. The unshifted state is optimized the same way, so
% dL is relative to the best Vsv at zero shift.
1;
function [L, prf] = local_L(x, v0, sc, m, rec, cfg, mc, nm, Tdisp, fb, st, wave, refit, ngn)
  v = v0 + sc*x; m.V.ev(1) = v(1); m.V.vc = v(2:end);
  L = -1e12; prf = [];
  if any(v < mc.vsmin) || any(v > mc.vsmax), return; end
  [Sn, ok] = lr_common('disp', struct(), m, cfg, Tdisp, fb, nm, 'both');
  if ~ok, return; end
  L = 0;
  for r = 1:numel(rec)
    lr = st.lin{r};
    if refit, for g = 1:ngn, lr = nuis_relin(rec(r), Sn.Cf{wave(r)}, lr, cfg, st.sig, st.rho, mc, nm, true); end, end
    [~, Lr] = nuis_relin(rec(r), Sn.Cf{wave(r)}, lr, cfg, st.sig, st.rho, mc, nm); L = L + Lr;
  end
  if isfield(cfg, 's2d') && ~isempty(cfg.s2d), L = L + disp_loglike_s2(Sn, cfg, st.dl); end
  L = L + lr_common('logprior', m, cfg, mc);
  if nargout > 1, prf = lr_common('profiles', Sn, (0:2:400)', cfg); end
end

addpath('../run_MINEOS/shims'); addpath('functions');
tag = 'nomelt2g_x03_taudj_sx';
S = load(['setup_' tag '.mat']); rec = S.rec; cfg = S.cfg; mc = S.mc; nm = S.nm; Tdisp = S.Tdisp; fb = S.fb;
ens = str2num(getenv('ENS')); NGN = 5; sc = 0.2;       % Vsv search variable y: dVsv = sc*(y - 1) km/s (offset 1 so the initial simplex steps are 0.01 km/s)
A = [0 0.01 0.02 0.04 -0.01 -0.02];                   % order: warm starts outward from zero
z = (0:2:400)'; X = [];
for e = 1:10, c = load(sprintf('results/%s/step2/chain_%s_%02d.mat', tag, tag, e), 'sv'); X(:, e) = mean(c.sv.xi, 2); end
in = z >= cfg.zmin & z <= cfg.zmax; bs = z >= 7 & z < 60; bd = z >= 160 & z < 250; bm = z >= 60 & z < 160;
Xc = X(in, :) - mean(X(in, :), 2); [U, ~] = svd(Xc, 'econ');
u = zeros(size(z)); u(in) = U(:, 1); u = u / mean(u(bs));
uf = @(zq) interp1(z, u, min(max(zq, z(1)), z(end)));
nrec = numel(rec); wave = [rec.wave]';
opts = optimset('TolX', 0.005, 'TolFun', 0.5, 'MaxFunEvals', 600, 'Display', 'off');
for e = ens
  c = load(sprintf('results/%s/step2/chain_%s_%02d.mat', tag, tag, e), 'st'); st = c.st;
  v0 = [st.m.V.ev(1); st.m.V.vc(:)];
  R = NaN(numel(A), 12); xbest = zeros(size(v0)); t0 = tic;
  for ia = 1:numel(A)
    a = A(ia); m = st.m;
    m.X.vc = m.X.vc + a*uf(m.X.zc); m.X.ev(1) = m.X.ev(1) + a*uf(cfg.zmin);
    Lfun = @(y) -local_L(y - 1, v0, sc, m, rec, cfg, mc, nm, Tdisp, fb, st, wave, false, 0);
    if ia == 5, xbest = xs0; end                     % negative shifts: restart from zero shift's optimum
    L0f = -Lfun(ones(size(v0)));                     % Vsv of the end state
    [y, fv, ~, out] = fminsearch(Lfun, xbest + 1, opts); x = y - 1;
    if ia == 1, xs0 = x; end
    xbest = x;
    [Lr, prf] = local_L(x, v0, sc, m, rec, cfg, mc, nm, Tdisp, fb, st, wave, true, NGN);
    dv = sc*x;
    R(ia, :) = [a, mean(prf(bs,3)), mean(prf(bm,3)), mean(prf(bd,3)), L0f, -fv, Lr, out.funcCount, ...
                mean(prf(bs,1)), mean(prf(bm,1)), mean(prf(bd,1)), max(abs(dv))];
    printf('ens %d shift %+.3f: L(Vsv end state) %.1f  L(Vsv refit) %.1f  +nuisance refit %.1f  (%d evals, max |dVsv| %.3f km/s, %.0f s)\n', ...
           e, a, R(ia,5), R(ia,6), R(ia,7), out.funcCount, R(ia,12), toc(t0)); fflush(stdout);
  end
  save(sprintf('ridge_offline_vs_%02d.mat', e), 'R', 'A', 'u', 'z');
  [~, o] = sort(R(:,1)); R = R(o, :); i0 = find(R(:,1) == 0);
  printf('\nensemble %d (%.0f s); dL relative to the unshifted state with Vsv re-fitted\n', e, toc(t0));
  printf('   shift   xi 7-60  60-160 160-250   Vsv 7-60  60-160 160-250   dL Vsv fixed   dL Vsv refit   +nuis refit\n');
  for ia = 1:size(R, 1)
    printf('  %+6.3f   %6.3f  %6.3f  %6.3f    %6.3f  %6.3f  %6.3f   %11.1f   %11.1f   %11.1f\n', R(ia,1:4), R(ia,9:11), ...
           R(ia,5) - R(i0,6), R(ia,6) - R(i0,6), R(ia,7) - R(i0,7));
  end
end

