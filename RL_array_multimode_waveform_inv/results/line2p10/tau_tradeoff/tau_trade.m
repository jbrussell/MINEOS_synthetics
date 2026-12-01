function D = tau_trade(W, tag)
% per-sample tau errors, Love-fundamental velocity error and shallow vsh/vsv/xi errors of run <tag>
U = load(fullfile(W, ['setup_' tag '.mat']), 'cfg', 'pd', 'CtrueL', 'CtrueR', 'Tdisp', 'fb');
TD = U.pd.true_delay; if exist(['td_' tag '.mat'], 'file'), q = load(['td_' tag '.mat']); TD = q.td; end

P = load(fullfile(W, ['figs_' tag '/posterior_summary_' tag '.mat'])); P = P.P;
z = P.z(:); iz = z >= 7+5.4 & z < 60+5.4;
vt = P.vsv.true(:); ht = P.vsh.true(:); xt = P.xi.true(:);
Tf = 1 ./ U.fb(:); [~, i16] = min(abs(Tf - 16.15)); [~, i20] = min(abs(Tf - 20)); [~, i30] = min(abs(Tf - 30));
Tf_ = 1 ./ U.fb(:); D = struct('ens', [], 'dc16', [], 'dc30', [], 'dcR16', [], 'xi', [], 'vsh', [], 'vsv', [], 'tL16', [], 'tL20', [], 'tL30', [], 'tR16', [], 'logL', []);
for e = 1:P.nens
  C = load(fullfile(W, sprintf('chain_%s_%02d.mat', tag, e))); sv = C.sv; ns = size(sv.xi, 2);
  D.ens   = [D.ens; e*ones(ns,1)];
  D.dc16  = [D.dc16; 100*(squeeze(sv.CL(1,1,:)) / U.CtrueL(1,1) - 1)];
  D.dc30  = [D.dc30; 100*(squeeze(sv.CL(4,1,:)) / U.CtrueL(4,1) - 1)];
  D.dcR16 = [D.dcR16; 100*(squeeze(sv.CR(1,1,:)) / U.CtrueR(1,1) - 1)];
  D.xi  = [D.xi;  mean(sv.xi(iz,:)  - xt(iz), 1)'];
  D.vsh = [D.vsh; 100*mean(sv.vsh(iz,:) ./ ht(iz) - 1, 1)'];
  D.vsv = [D.vsv; 100*mean(sv.vsv(iz,:) ./ vt(iz) - 1, 1)'];
  D.logL = [D.logL; sv.L(end-ns+1:end)];
  if isfield(sv, 'tauc') && ~isempty(sv.tauc) && ~(isfield(U.cfg,'fix_tau') && U.cfg.fix_tau)
    Kt = size(sv.tauc, 3);
    tL = U.cfg.Psit(:,1:Kt) * reshape(sv.tauc(1,1,:,:), Kt, ns) - TD{1}(:,1);
    tR = U.cfg.Psit(:,1:Kt) * reshape(sv.tauc(2,1,:,:), Kt, ns) - TD{2}(:,1);
    D.tL16 = [D.tL16; tL(i16,:)']; D.tL20 = [D.tL20; tL(i20,:)']; D.tL30 = [D.tL30; tL(i30,:)']; D.tR16 = [D.tR16; tR(i16,:)'];
  end
end
D.Del0 = 4961.5; D.cL16 = U.CtrueL(1,1);
end
