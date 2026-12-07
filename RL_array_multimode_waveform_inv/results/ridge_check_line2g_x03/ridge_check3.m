% Per-ensemble shallow vs deep error of xi and Vsv for all line2g_x03_taudj_sx runs, including the
% joint-move runs jb and jb2. Run from the work directory. Writes ridge_check3.txt and
% ridge_check3_xi.png, ridge_check3_vsv.png. log L: the gap to the true model's log L of each run
% (runs with update_ref 'burnin' end with different references, so raw log L does not compare).
runs = {'line2g_x03_taudj_sx','line2g_x03_taudj_sxstrong','line2g_x03_taudj_sxweak','line2g_x03_taudj_sx_noxp', ...
        'line2g_x03_taudj_sx_truestart','line2g_x03_taudj_sx_blk','line2g_x03_taudj_sx_jb','line2g_x03_taudj_sx_jb2','line2g_s1R_taudj_sx_jb2','line2g_s1R_taudj_sx_jb2_rs','line2g_x03_taudj_sx_jb2_rs_wc','line2g_x03_taudj_sx_jb2_rs_wc_lb','line2g_x03_taudj_sx_jb2_rs_wc_lbfc'};
lab  = {'sx (9e-5)','sxstrong (4.5e-5)','sxweak (1.8e-4)','noxp (\xi\rightarrow1 prior off)','truestart (oracle)', ...
        'blk (block moves)','jb (joint move, Hessian bug)','jb2 (joint move, fixed)','s1R jb2 (Rayleigh-only step 1, no step-2 disp)','s1R jb2 + restart (2nd burn-in)','jb2 + restart + width cap','jb2 + restart + cap + lin\_burnin','... + fcont\_burn [50 25 0]'};
bands = [7 60; 60 160; 160 250];
T = load('setup_line2g_x03_taudj_sx_jb2.mat', 'tru', 'zplot'); z = T.zplot(:);
for k = 1:3, ib{k} = z >= bands(k,1) & z < bands(k,2); end
truX = cellfun(@(i) mean(T.tru.xi(i)), ib); truV = cellfun(@(i) mean(T.tru.vsv(i)), ib);
R = [];   % run ens gap xi1..3 vsv1..3
for r = 1:numel(runs)
  t = runs{r}; txt = fileread(sprintf('results/%s/figures/summary.txt', t));
  Lt = str2double(regexp(txt, 'true model ([0-9.]+)', 'tokens', 'once'));
  for e = 1:10, if ~exist(sprintf('results/%s/step2/chain_%s_%02d.mat', t, t, e), 'file'), continue; end
    s = load(sprintf('results/%s/step2/chain_%s_%02d.mat', t, t, e));
    L = s.sv.L; nb = numel(L) - size(s.sv.xi, 2)*5;
    xm = mean(s.sv.xi, 2); vm = mean(s.sv.vsv, 2);
    R(end+1,:) = [r e Lt-median(L(nb+1:end)) cellfun(@(i) mean(xm(i)), ib) cellfun(@(i) mean(vm(i)), ib)];
  end
end
save('-ascii', 'ridge_check3.txt', 'R');
mk = {'o','s','^','d','p','v','h','*','x','+','o','s','d'};
col = [0 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; 0.49 0.18 0.56; 0.2 0.6 0.2; 0.9 0.2 0.5; 0.55 0.55 0.55; 0 0 0; 0.85 0 0; 0 0.6 0.9; 1 0.5 0; 0.6 0.3 0; 0.3 0.3 0.3];
nt = R(:,1) ~= 5;
for v = 1:2
  if v == 1, E = R(:,4:6) - truX; nm = '\xi'; un = ''; fn = 'ridge_check3_xi.png';
  else,      E = R(:,7:9) - truV; nm = 'V_{SV}'; un = ' (km/s)'; fn = 'ridge_check3_vsv.png'; end
  err = mean(abs(E), 2); h = [];
  figure('visible', 'off', 'position', [0 0 1400 560]);
  subplot(1,2,1); hold on;
  for r = 1:numel(runs), ii = R(:,1) == r;
    h(r) = plot(E(ii,1), E(ii,3), mk{r}, 'color', col(r,:), 'markersize', 7 + 2*(r >= 7), 'linewidth', 1 + (r >= 8));
    if r < 8, set(h(r), 'markerfacecolor', col(r,:)); end
  end
  h(end+1) = plot(0, 0, 'k+', 'markersize', 16, 'linewidth', 2); grid on;
  xl = xlim; yl = ylim; pd = 0.05*diff(xl); xlim([min(xl(1), -pd) max(xl(2), pd)]); pd = 0.05*diff(yl); ylim([min(yl(1), -pd) max(yl(2), pd)]);
  c = corr(E(nt,1), E(nt,3));
  xlabel(sprintf('%s error, 7-60 km (ensemble mean - true)%s', nm, un)); ylabel(sprintf('%s error, 160-250 km (ensemble mean - true)%s', nm, un));
  title(sprintf('Shallow vs deep %s error per ensemble (r = %.2f, %d non-oracle ensembles)', nm, c, nnz(nt)));
  legend(h, [lab {'truth'}], 'location', 'northeastoutside', 'fontsize', 8);
  subplot(1,2,2); hold on;
  for r = 1:numel(runs), ii = R(:,1) == r;
    q = plot(R(ii,3), err(ii), mk{r}, 'color', col(r,:), 'markersize', 7 + 2*(r >= 7), 'linewidth', 1 + (r >= 8));
    if r < 8, set(q, 'markerfacecolor', col(r,:)); end
  end
  grid on; c2 = corr(R(nt,3), err(nt));
  xlabel('log L(true) - median log L of the T = 1 chain (sampling phase)'); ylabel(sprintf('mean |%s band error|%s (3 bands, 7-250 km)', nm, un));
  title(sprintf('Misfit gap vs %s error per ensemble (r = %.2f, non-oracle)', nm, c2));
  print('-dpng', '-r110', fn); close all;
  printf('%s: corr(shallow, deep) %.2f, corr(gap, |err|) %.2f\n', nm, c, c2);
  for r = 1:numel(runs), ii = R(:,1) == r;
    printf('  %-32s shallow %+.3f deep %+.3f  mean|err| %.3f  gap %5.0f-%5.0f\n', lab{r}, mean(E(ii,1)), mean(E(ii,3)), mean(err(ii)), min(R(ii,3)), max(R(ii,3)));
  end
end
