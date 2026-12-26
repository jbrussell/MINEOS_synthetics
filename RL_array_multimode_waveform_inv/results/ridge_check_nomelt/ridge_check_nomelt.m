% Per-ensemble xi and Vsv trade-off for the NoMelt run nomelt2g_x03_def_lb, with the run means of the earlier
% NoMelt runs (their chain files are not kept). Run from the work directory (needs setup_<tag>.mat and the
% chain files in results/<tag>/step2/). Writes ridge_nomelt_xi.png, ridge_nomelt_vsv.png, ridge_nomelt.txt.
graphics_toolkit('gnuplot');
t = 'nomelt2g_x03_def_lb';
bands = [7 60; 60 160; 160 250; 250 350];
T = load(sprintf('setup_%s.mat', t), 'tru', 'zplot'); z = T.zplot(:);
for k = 1:4, ib{k} = z >= bands(k,1) & z < bands(k,2); end
truX = cellfun(@(i) mean(T.tru.xi(i)), ib); truV = cellfun(@(i) mean(T.tru.vsv(i)), ib);
txt = fileread(sprintf('results/%s/figures/summary.txt', t));
Lt = str2double(regexp(txt, 'true model ([0-9.]+)', 'tokens', 'once'));
R = []; PX = {}; PV = {}; P5 = {};
for e = 1:4
  s = load(sprintf('results/%s/step2/chain_%s_%02d.mat', t, t, e));
  L = s.sv.L; nb = numel(L) - size(s.sv.xi, 2)*5;
  xm = mean(s.sv.xi, 2); vm = mean(s.sv.vsv, 2);
  PX{e} = [xm prctile(s.sv.xi, [5 95], 2)]; PV{e} = [vm prctile(s.sv.vsv, [5 95], 2)];
  R(end+1,:) = [e Lt-median(L(nb+1:end)) cellfun(@(i) mean(xm(i)), ib) cellfun(@(i) mean(vm(i)), ib)];
end
save('-ascii', 'ridge_nomelt.txt', 'R');
% earlier NoMelt runs: means over their 4 ensembles (results/nomelt2g_x03_def/README.txt), errors 7-60 / 160-250 km
old = {'taudj-sx (no joint move)', [-0.049 0.055 0.040], [-0.031 0.043 0.029], [6158 6711];
       'taudj-sx-jm (joint move)', [-0.030 0.050 0.033], [-0.025 0.019 0.018], [5340 5703];
       'def (burnin, update rejected)', [0.003 0.024 0.017], [-0.023 -0.033 0.023], [3934 5965]};
col = [0 0.45 0.74; 0.85 0.33 0.10; 0.2 0.6 0.2; 0.49 0.18 0.56];
for v = 1:2
  if v == 1, E = R(:,3:6) - truX; P = PX; tr = T.tru.xi; nm = '\xi'; un = ''; fn = 'ridge_nomelt_xi.png'; oi = 2;
  else,      E = R(:,7:10) - truV; P = PV; tr = T.tru.vsv; nm = 'V_{SV}'; un = ' (km/s)'; fn = 'ridge_nomelt_vsv.png'; oi = 3; end
  err = mean(abs(E(:,1:3)), 2);
  figure('visible', 'off', 'position', [0 0 1700 560]);
  subplot(1,3,1); hold on; h = [];
  for e = 1:4, h(e) = plot(E(e,1), E(e,3), 'o', 'color', col(e,:), 'markerfacecolor', col(e,:), 'markersize', 10); end
  om = {'s','d','^'};
  for k = 1:3, h(end+1) = plot(old{k,oi}(1), old{k,oi}(2), om{k}, 'color', [0.5 0.5 0.5], 'markersize', 10, 'linewidth', 1.5); end
  h(end+1) = plot(0, 0, 'k+', 'markersize', 18, 'linewidth', 2); grid on;
  xl = xlim; yl = ylim; m = max(abs([xl yl])); xlim([-m m]); ylim([-m m]); plot([-m m], [0 0], 'k:'); plot([0 0], [-m m], 'k:');
  xlabel(sprintf('%s error 7-60 km%s', nm, un)); ylabel(sprintf('%s error 160-250 km%s', nm, un));
  title(sprintf('Shallow vs deep %s error (ensemble mean - true)', nm));
  legend(h, [arrayfun(@(e) sprintf('def-lb ens %d', e), 1:4, 'uniformoutput', false), cellfun(@(s) [s ' (run mean)'], old(:,1)', 'uniformoutput', false), {'truth'}], 'location', 'southwest', 'fontsize', 9);
  subplot(1,3,2); hold on;
  for e = 1:4, plot(R(e,2), err(e), 'o', 'color', col(e,:), 'markerfacecolor', col(e,:), 'markersize', 10); end
  for k = 1:3, plot(mean(old{k,4}), old{k,oi}(3), om{k}, 'color', [0.5 0.5 0.5], 'markersize', 10, 'linewidth', 1.5);
    plot(old{k,4}, old{k,oi}([3 3]), '-', 'color', [0.5 0.5 0.5]); end
  grid on; xlabel('log L(true) - median log L, T = 1 chain'); ylabel(sprintf('mean |%s band error|%s, 7-250 km', nm, un));
  yl = ylim; ylim([yl(1) yl(2)*1.08]); title('Misfit gap vs error (grey: run mean, gap range)');
  subplot(1,3,3); hold on; hp = [];
  for e = 1:4, hp(e) = plot(P{e}(:,1), z, '-', 'color', col(e,:), 'linewidth', 1.8); end
  hp(5) = plot(tr, z, 'r-', 'linewidth', 1.5); hp(6) = plot(T.tru.xi*0 + (v==1), z, 'k--');
  for e = 1:4, plot(P{e}(:,2), z, ':', 'color', col(e,:)); plot(P{e}(:,3), z, ':', 'color', col(e,:)); end
  set(gca, 'ydir', 'reverse'); ylim([0 350]); grid on; ylabel('depth below seafloor (km)'); xlabel(sprintf('%s%s', nm, un));
  if v == 2, delete(hp(6)); hp(6) = []; xlim([4.0 4.9]); else, xlim([0.88 1.15]); end
  for k = 2:4, plot(xlim, bands(k,1)*[1 1], 'color', [0.7 0.7 0.7]); end
  title(sprintf('%s per ensemble (colours as left): mean, 5-95%% dotted; red = true', nm));
  print('-dpng', '-r110', fn); close all;
  printf('%s: per ensemble errors by band (7-60 / 60-160 / 160-250 / 250-350 km), gap\n', nm);
  for e = 1:4, printf('  ens %d: %+.3f %+.3f %+.3f %+.3f  mean|err| %.3f  gap %.0f\n', e, E(e,:), err(e), R(e,2)); end
end
