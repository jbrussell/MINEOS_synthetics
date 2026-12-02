function branch1(W, S, tag)
addpath(fullfile(W, '../run_MINEOS/shims')); addpath(fullfile(W, 'functions'));
old = cd(W);
U = load(['setup_' tag '.mat']); P0 = load(U.opt.prepfile); P0 = P0.P;
u = load(['refupd_' tag '.mat']); u = u.U; Pu = load(u.prepfile); Pu = Pu.P;
[rec, cfg, Cu] = apply_reference(U.rec, U.cfg, Pu, U.Tdisp, U.fb); L = cfg.lin;
z = L.z(:); mt = struct('vsv', card_at_depth(P0.card_true,'vsv',z+cfg.zw)/1000, 'vsh', card_at_depth(P0.card_true,'vsh',z+cfg.zw)/1000);
CLl = mineos_lin_disp(L, mt.vsv, mt.vsh, [], 'love');
Ct = disp_to_band(U.CtrueL, U.Tdisp, U.fb); tdL = rec(1).Del0 * (1./Ct - 1./Cu{1});
fixtau = isfield(U.opt,'fix_tau') && U.opt.fix_tau;
P = load(['figs_' tag '/posterior_summary_' tag '.mat']); P = P.P; zp = P.z(:); iz = zp >= 12.4 & zp < 65.4;
T = U.Tdisp(:); Tf = 1./U.fb(:); ks = [1 2 4 6];
fprintf('== %s: linearization error of the true model, Love branch 1 (%%) at T %s: %s\n', tag, mat2str(T(ks)',3), mat2str(100*(CLl(ks,2)./U.CtrueL(ks,2)-1)',2));
fprintf('   branch 0 for reference: %s\n', mat2str(100*(CLl(ks,1)./U.CtrueL(ks,1)-1)',2));
fprintf('ens  xi7-60 | L1 c err vs lin truth (%%) at %s s | L0 same | tau L1 err 16/20/31 s\n', mat2str(T(ks)',3));
X = [];
for e = 1:10
  C = load(sprintf('chain_%s_%02d.mat', tag, e)); sv = C.sv;
  c1 = 100*(mean(sv.CL(ks,2,:),3)./CLl(ks,2) - 1); c0 = 100*(mean(sv.CL(ks,1,:),3)./CLl(ks,1) - 1);
  xi = mean(mean(sv.xi(iz,:),1)) - mean(P.xi.true(iz));
  if fixtau, t1 = [0 0 0]; else
    Kt = size(sv.tauc,3); tt = cfg.Psit(:,1:Kt) * reshape(sv.tauc(1,2,:,:), Kt, []) - tdL(:,2); tt = mean(tt,2);
    t1 = arrayfun(@(p) tt(find(abs(Tf-p)==min(abs(Tf-p)),1)), [16.15 20 31]); end
  fprintf('%2d  %+.3f | %s | %s | %s\n', e, xi, sprintf('%+5.2f ', c1), sprintf('%+5.2f ', c0), sprintf('%+5.1f ', t1));
  X = [X; xi c1(1) c0(1) t1(1)];
end
r = corr(X); fprintf('corr shallow xi ~ L1 c16 %.2f | ~ L0 c16 %.2f | ~ tauL1 16 %.2f\n', r(1,2), r(1,3), r(1,4));
cd(old);
end
