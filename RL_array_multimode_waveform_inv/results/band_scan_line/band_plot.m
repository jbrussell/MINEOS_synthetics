% BAND_PLOT  figure of band_scan_ngn12.mat: log L along truth -> ensemble-mean lines, per band
R = load('band_scan_ngn12.mat'); t = R.t; i0 = abs(t) < 1e-9;
set(0, 'defaultfigurevisible', 'off'); fig = figure('position', [50 50 1500 450]);
kk = find(any(isfinite(R.L(:, :, 1)), 1)); col = lines(numel(kk)); bl = {'full band (17-100 s)', 'low-passed at 40 s', 'low-passed at 30 s'};
for b = 1:3
    subplot(1, 3, b); hold on; box on; grid on; lg = {};
    for j = 1:numel(kk)
        k = kk(j); L = R.L(:, k, b);
        plot(t, L - L(i0), '-o', 'color', col(j, :), 'linewidth', 1.5, 'markersize', 3);
        lg{end+1} = sprintf('truth -> %s', R.names{R.pairs(k, 2)}); %#ok<SAGROW>
    end
    yl = ylim; plot([0 0], yl, 'k:'); plot([1 1], yl, 'k:');
    xlabel('t (0 = truth, 1 = ensemble mean)'); ylabel('log L - log L(truth)'); title(bl{b});
    legend(lg, 'location', 'southwest', 'interpreter', 'none');
end
print(fig, '-dpng', '-r110', 'band_scan.png');
