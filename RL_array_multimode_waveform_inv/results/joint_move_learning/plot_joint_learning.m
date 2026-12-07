% Intermediate states of the learned joint Vsv + xi move (joint_move.m) of one ensemble of
% line2g_s1R_taudj_sx_jb2_rs: the end of the first burn-in (chain_*_burn.mat) and checkpoints
% taken during the second burn-in after the restart (jsnap/ck_EE_<time>.mat, copies of the
% sampler's own checkpoints). Diagnostics only. Run from the work directory:
%   octave --eval "addpath('<this folder>'); plot_joint_learning('<jsnap dir>', 1)"
function plot_joint_learning(snapdir, ens)
if nargin < 2, ens = 1; end
tag = 'line2g_s1R_taudj_sx_jb2_rs';
B = load(sprintf('chain_%s_%02d_burn.mat', tag, ens)); j0 = B.Sf{1}.jc;
f = dir(fullfile(snapdir, sprintf('ck_%02d_*.mat', ens))); C = {}; its = [];
for i = 1:numel(f)
  c = load(fullfile(snapdir, f(i).name), 'info', 'it');
  if ~isfield(c.info, 'jc') || any(its == c.it), continue; end
  C{end+1} = c.info.jc; its(end+1) = c.it;
end
[its, o] = sort(its); C = C(o);
% Hessians: end of burn-in 1, then each new one in burn-in 2 (the latest checkpoint after it)
HS = struct('lab', {}, 'jc', {});
HS(1).lab = 'burn-in 1, it 750'; HS(1).jc = j0;
nh2 = cellfun(@(c) size(c.hhist, 1), C) - size(j0.hhist, 1);   % Hessians done in burn-in 2
for q = 1:max([nh2 0])
  k = find(nh2 >= q, 1); HS(end+1).lab = sprintf('burn-in 2, it %d', C{k}.hhist(size(j0.hhist,1) + q, 1)); HS(end).jc = C{k};
  if nh2(k) > q, HS(end).jc = []; HS(end) = []; end          % (no checkpoint between two Hessians)
end
zg = j0.zg; sc = j0.scale; ng = numel(zg); nb = size(j0.Bz, 2);
zb = linspace(zg(1), zg(end), nb);
labs = [arrayfun(@(i) sprintf('V%d', i), 1:nb, 'uni', 0), arrayfun(@(i) sprintf('\\xi%d', i), 1:nb, 'uni', 0)];
% ---- figure 1: Hessian, its eigen-decomposition and the resulting directions ----
nH = numel(HS);
figure('visible', 'off', 'position', [0 0 1500 330*nH]);
for r = 1:nH
  jc = HS(r).jc; H = jc.H; A = -(H + H')/2; d = sqrt(abs(diag(A)));
  R = A ./ (d * d');                                   % curvature normalized to a correlation-like matrix
  nul = d.^2 < 1e-9*max(d.^2); R(nul, :) = NaN; R(:, nul) = NaN;   % basis functions with no effect (no nodes there): blank
  subplot(nH, 4, 4*r - 3); imagesc(R, [-1 1]); colormap(gca, [1 1 1; jet(64)]); R(isnan(R)) = -1.1; imagesc(R, [-1.1 1]); axis image; colorbar;
  set(gca, 'xtick', 1:2*nb, 'xticklabel', labs, 'ytick', 1:2*nb, 'yticklabel', labs, 'fontsize', 7);
  title(sprintf('%s: -H / sqrt(diag)', HS(r).lab), 'fontsize', 8);
  [U, M] = eig(A); mu = diag(M); [mu, o] = sort(mu, 'descend'); U = U(:, o);
  subplot(nH, 4, 4*r - 2); semilogy(1:numel(mu), max(mu, 1e-12), 'ko-', 'markerfacecolor', 'k'); grid on; hold on;
  semilogy([1 numel(mu)], 1e-9*max(mu)*[1 1], 'r--');
  xlabel('eigenvalue index'); ylabel('\mu (curvature, log-post per unit^2)');
  title(sprintf('eigenvalues of -H (%d kept); f_0 = %.0f', numel(jc.lh), jc.hhist(end, 5)), 'fontsize', 8);
  % directions actually proposed: amplitude = step * sqrt(lh) (1-sigma), physical units
  nd = min(3, numel(jc.lh)); cl = lines(nd);
  subplot(nH, 4, 4*r - 1); hold on;
  for q = 1:nd, a = jc.step(2)*sqrt(jc.lh(q)); plot(a*jc.Eh(1:ng, q)*sc(1), zg, '-', 'color', cl(q,:), 'linewidth', 1.5); end
  set(gca, 'ydir', 'reverse'); grid on; xlabel('\delta V_{SV} (km/s)'); ylabel('depth (km)');
  title('3 flattest Hessian directions (1\sigma proposal)', 'fontsize', 8);
  subplot(nH, 4, 4*r); hold on;
  for q = 1:nd, a = jc.step(2)*sqrt(jc.lh(q)); plot(a*jc.Eh(ng+1:end, q)*sc(2), zg, '-', 'color', cl(q,:), 'linewidth', 1.5); end
  set(gca, 'ydir', 'reverse'); grid on; xlabel('\delta\xi'); legend(arrayfun(@(q) sprintf('#%d width %.2g', q, sqrt(jc.lh(q))), 1:nd, 'uni', 0), 'fontsize', 7, 'location', 'southeast');
  title(sprintf('hess step %.3g', jc.step(2)), 'fontsize', 8);
end
print('-dpng', '-r110', sprintf('joint_hessian_%s_%02d.png', tag, ens)); close all;
% ---- figure 2: covariance directions, from the buffer of recent states ----
CS = [{j0}, C(end)]; cl2 = {'burn-in 1, it 750', sprintf('burn-in 2, it %d', its(end))};
figure('visible', 'off', 'position', [0 0 1500 660]);
for r = 1:2
  jc = CS{r}; Bf = jc.buf(:, 1:jc.nbuf);
  subplot(2, 4, 4*r - 3); plot(Bf(1:ng, 1:10:end)*sc(1), zg, '-', 'color', [0.7 0.7 0.7]); hold on;
  plot(mean(Bf(1:ng, :), 2)*sc(1), zg, 'k-', 'linewidth', 2); set(gca, 'ydir', 'reverse'); grid on;
  xlabel('V_{SV} (km/s)'); ylabel('depth (km)'); title(sprintf('%s: %d buffered states (every 10th)', cl2{r}, jc.nbuf), 'fontsize', 8);
  subplot(2, 4, 4*r - 2); plot(Bf(ng+1:end, 1:10:end)*sc(2), zg, '-', 'color', [0.7 0.7 0.7]); hold on;
  plot(mean(Bf(ng+1:end, :), 2)*sc(2), zg, 'k-', 'linewidth', 2); set(gca, 'ydir', 'reverse'); grid on; xlabel('\xi');
  title('3 coolest temperatures pooled', 'fontsize', 8);
  nd = numel(jc.lc); cl = lines(nd);
  subplot(2, 4, 4*r - 1); hold on;
  for q = 1:nd, a = jc.step(1)*sqrt(jc.lc(q)); plot(a*jc.Ec(1:ng, q)*sc(1), zg, '-', 'color', cl(q,:), 'linewidth', 1.5); end
  set(gca, 'ydir', 'reverse'); grid on; xlabel('\delta V_{SV} (km/s)'); title('covariance eigenvectors (1\sigma proposal)', 'fontsize', 8);
  subplot(2, 4, 4*r); hold on;
  for q = 1:nd, a = jc.step(1)*sqrt(jc.lc(q)); plot(a*jc.Ec(ng+1:end, q)*sc(2), zg, '-', 'color', cl(q,:), 'linewidth', 1.5); end
  set(gca, 'ydir', 'reverse'); grid on; xlabel('\delta\xi');
  legend(arrayfun(@(q) sprintf('#%d \\lambda %.3g', q, jc.lc(q)), 1:nd, 'uni', 0), 'fontsize', 7, 'location', 'southeast');
  title(sprintf('cov step %.3g', jc.step(1)), 'fontsize', 8);
end
print('-dpng', '-r110', sprintf('joint_cov_%s_%02d.png', tag, ens)); close all;
% ---- figure 3: learning history (burn-in 1, then burn-in 2 offset by 750) ----
h1 = j0.hist; hh1 = j0.hhist; jl = C{end}; nh0 = size(h1, 1); nhh0 = size(hh1, 1);
h2 = jl.hist(nh0+1:end, :); h2(:,1) = h2(:,1) + 750; hh2 = jl.hhist(nhh0+1:end, :); hh2(:,1) = hh2(:,1) + 750;
h = [h1; h2]; hh = [hh1; hh2];
figure('visible', 'off', 'position', [0 0 1400 750]);
subplot(2,2,1); semilogy(h(:,1), h(:,3), 'o-', h(:,1), h(:,4), 's-'); grid on; hold on; yl = ylim; plot([750 750], yl, 'k--');
legend('\lambda_1', '\lambda_2', 'restart'); xlabel('burn-in iteration (2nd burn-in after 750)'); title('covariance eigenvalues (scaled units^2)');
subplot(2,2,2); semilogy(h(:,1), h(:,5), 'o-', h(:,1), h(:,6), 's-'); grid on; hold on; yl = ylim; plot([750 750], yl, 'k--');
legend('step cov', 'step hess', 'restart'); xlabel('burn-in iteration'); title('adapted step multipliers (target acceptance 30 %)');
subplot(2,2,3); plot(h(:,1), 100*h(:,7), 'o-', h(:,1), 100*h(:,8), 's-'); grid on; hold on; plot([0 max(h(:,1))], [30 30], 'k:'); plot([750 750], [0 100], 'k--');
legend('cov', 'hess', 'target', 'restart'); xlabel('burn-in iteration'); ylabel('%'); title('T = 1 acceptance in each 50-iteration window');
subplot(2,2,4); semilogy(hh(:,1), hh(:,3), 'v-', hh(:,1), hh(:,4), '^-'); grid on; hold on; yl = ylim; plot([750 750], yl, 'k--');
for i = 1:size(hh, 1), text(hh(i,1), hh(i,4)*2, sprintf('%.0f', hh(i,5)), 'fontsize', 7, 'horizontalalignment', 'center'); end
legend('\mu_{min}', '\mu_{max}', 'restart', 'location', 'southeast'); xlabel('burn-in iteration');
title('Hessian eigenvalue range at each computation (labels: log-posterior of the T = 1 state)');
print('-dpng', '-r110', sprintf('joint_history_%s_%02d.png', tag, ens)); close all;
end
