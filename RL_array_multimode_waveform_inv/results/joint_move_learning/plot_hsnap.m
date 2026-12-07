% Every Hessian of the joint Vsv + xi move of one ensemble, from jc.hsnap (kept since commit f86aa95):
% normalized curvature, eigenvalues, and the 3 widest kept directions at their Laplace widths
% (step multiplier 1; scaled units -> km/s and xi). Run from the work directory.
function plot_hsnap(tag, ens, its)
c = load(sprintf('chain_%s_%02d.mat', tag, ens), 'info'); jc = c.info.jc; hs = jc.hsnap;
burn = [ones(1, find(diff([hs.it]) < 0, 1)), 2*ones(1, numel(hs) - find(diff([hs.it]) < 0, 1))];
if nargin < 3, its = 1:numel(hs); end
zg = jc.zg; sc = jc.scale; ng = numel(zg); nb = size(jc.Bz, 2); nH = numel(its);
labs = [arrayfun(@(i) sprintf('V%d', i), 1:nb, 'uni', 0), arrayfun(@(i) sprintf('\\xi%d', i), 1:nb, 'uni', 0)];
figure('visible', 'off', 'position', [0 0 1500 300*nH]);
for r = 1:nH
  q = its(r); h = hs(q); A = -(h.H + h.H')/2; d = sqrt(abs(diag(A))); R = A ./ (d*d');
  nul = d.^2 < 1e-9*max(d.^2); R(nul, :) = -1.1; R(:, nul) = -1.1;
  lab = sprintf('burn-in %d, it %d', burn(q), h.it);
  subplot(nH, 4, 4*r-3); imagesc(R, [-1.1 1]); colormap(gca, [1 1 1; jet(64)]); axis image; colorbar;
  set(gca, 'xtick', 1:2*nb, 'xticklabel', labs, 'ytick', 1:2*nb, 'yticklabel', labs, 'fontsize', 7); title([lab ': -H / sqrt(diag)'], 'fontsize', 8);
  mu = sort(eig(A), 'descend');
  subplot(nH, 4, 4*r-2); semilogy(1:numel(mu), max(mu, 1e-12), 'ko-', 'markerfacecolor', 'k'); grid on; hold on; semilogy([1 numel(mu)], 1e-9*max(mu)*[1 1], 'r--');
  title(sprintf('eigenvalues of -H (%d kept); f_0 = %.0f', numel(h.lh), h.f0), 'fontsize', 8); xlabel('index');
  nd = min(3, numel(h.lh)); cl = lines(nd);
  subplot(nH, 4, 4*r-1); hold on; for k = 1:nd, plot(sqrt(h.lh(k))*h.Eh(1:ng, k)*sc(1), zg, '-', 'color', cl(k,:), 'linewidth', 1.5); end
  set(gca, 'ydir', 'reverse'); grid on; xlabel('\delta V_{SV} (km/s)'); ylabel('depth (km)'); title('3 widest directions at their (capped) Laplace width', 'fontsize', 8);
  subplot(nH, 4, 4*r); hold on; for k = 1:nd, plot(sqrt(h.lh(k))*h.Eh(ng+1:end, k)*sc(2), zg, '-', 'color', cl(k,:), 'linewidth', 1.5); end
  set(gca, 'ydir', 'reverse'); grid on; xlabel('\delta\xi');
  legend(arrayfun(@(k) sprintf('#%d width %.2g', k, sqrt(h.lh(k))), 1:nd, 'uni', 0), 'fontsize', 7, 'location', 'southeast');
end
print('-dpng', '-r110', sprintf('joint_hsnap_%s_%02d.png', tag, ens)); close all;
end
