% Offline ridge test (NoMelt end states, nomelt2g_x03_taudj_sx).
% Pushes each end state along the xi ridge (first principal component of the
% 10 ensemble-mean xi profiles) and evaluates the log-likelihood
%   Lfix : nuisance linearization point held at the end state's (what a
%          structural move in run_pt_LR.m is accepted on)
%   Lrel : nuisance re-fitted (NGN Gauss-Newton updates of tau, dth, B per record)
% Run from the work dir; ENS = ensembles, OUT = output file.
addpath('../run_MINEOS/shims'); addpath('functions');
tag = 'nomelt2g_x03_taudj_sx';
S = load(['setup_' tag '.mat']); rec = S.rec; cfg = S.cfg; mc = S.mc; nm = S.nm; Tdisp = S.Tdisp; fb = S.fb;
ens = str2num(getenv('ENS')); NGN = 5;
A = [-0.04 -0.02 -0.01 0 0.01 0.02 0.04 0.06];     % change of the 7-60 km band-mean xi
z = (0:2:400)'; X = [];
for e = 1:10, c = load(sprintf('results/%s/step2/chain_%s_%02d.mat', tag, tag, e), 'sv'); X(:, e) = mean(c.sv.xi, 2); end
in = z >= cfg.zmin & z <= cfg.zmax; bs = z >= 7 & z < 60; bd = z >= 160 & z < 250; bm = z >= 60 & z < 160;
Xc = X(in, :) - mean(X(in, :), 2); [U, Sg] = svd(Xc, 'econ');
u = zeros(size(z)); u(in) = U(:, 1); u = u / mean(u(bs));    % +1 in the shallow band mean
printf('ridge direction (PC1, %.0f %% of the between-ensemble variance): band means %.2f / %.2f / %.2f per unit shallow change\n', ...
    100*Sg(1,1)^2/sum(diag(Sg).^2), mean(u(bs)), mean(u(bm)), mean(u(bd)));
uf = @(zq) interp1(z, u, min(max(zq, z(1)), z(end)));
nrec = numel(rec); wave = [rec.wave]';
for e = ens
  c = load(sprintf('results/%s/step2/chain_%s_%02d.mat', tag, tag, e), 'st'); st = c.st;
  R = zeros(numel(A), 8); t0 = tic;
  for ia = 1:numel(A)
    m = st.m; a = A(ia);
    m.X.vc = m.X.vc + a*uf(m.X.zc); m.X.ev(1) = m.X.ev(1) + a*uf(cfg.zmin);
    [Sn, ok] = lr_common('disp', struct(), m, cfg, Tdisp, fb, nm, 'both');
    if ~ok, R(ia, :) = NaN; continue; end
    pr = lr_common('profiles', Sn, z, cfg); xi = pr(:, 3);
    Lf = zeros(nrec, 1); Lr = Lf;
    for r = 1:nrec
      [~, Lf(r)] = nuis_relin(rec(r), Sn.Cf{wave(r)}, st.lin{r}, cfg, st.sig, st.rho, mc, nm);
      lr = st.lin{r};
      for g = 1:NGN, lr = nuis_relin(rec(r), Sn.Cf{wave(r)}, lr, cfg, st.sig, st.rho, mc, nm, true); end
      [~, Lr(r)] = nuis_relin(rec(r), Sn.Cf{wave(r)}, lr, cfg, st.sig, st.rho, mc, nm);
    end
    Ld = 0; if isfield(cfg, 's2d') && ~isempty(cfg.s2d), Ld = disp_loglike_s2(Sn, cfg, st.dl); end
    lp = lr_common('logprior', m, cfg, mc);
    R(ia, :) = [a, mean(xi(bs)), mean(xi(bm)), mean(xi(bd)), sum(Lf) + Ld, sum(Lr) + Ld, Ld, lp];
  end
  save(sprintf('ridge_offline_%02d.mat', e), 'R', 'A', 'u', 'z');
  i0 = find(A == 0);
  printf('\nensemble %d (%.0f s)\n   shift   xi 7-60  60-160 160-250   dL fixed   dL refit  (dL disp)  dlogprior\n', e, toc(t0));
  for ia = 1:numel(A)
    printf('  %+6.3f   %6.3f  %6.3f  %6.3f   %9.1f  %9.1f  %8.1f  %8.1f\n', R(ia,1:4), R(ia,5) - R(i0,5), R(ia,6) - R(i0,6), R(ia,7) - R(i0,7), R(ia,8) - R(i0,8));
  end
  printf('   refit gain at zero shift (nuisance not fully converged at the end state): %.1f\n', R(i0,6) - R(i0,5));
end
