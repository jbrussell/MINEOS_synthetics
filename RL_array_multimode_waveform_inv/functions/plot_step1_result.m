function plot_step1_result(s1file, outfile, title_tag)
% plot_step1_result(s1file, outfile, title_tag)
%
% Summary figure of a saved step-1 result (D1_step1_Bayesian_disp.m or the
% linearized D1; opt.s1_file), from the file alone: the V_SV posterior
% (5-95 %, 16-84 %, mean) with the true model, the start and the final
% step-1 card; the Rayleigh fundamental-mode fit; and, where the file has
% them, the xi posterior, the Love fit and the ambient-noise Rayleigh sets.
% Used to archive the step 1 of every step-2 run (results/<run>/step1/).
if nargin < 3 || isempty(title_tag), [~, title_tag] = fileparts(s1file); end
S = load(s1file);
u = []; if isfield(S, 's1_unc'), u = S.s1_unc; end
zw = max(S.card_start.z(S.card_start.vsv == 0 & S.card_start.z < 20));     % water depth (km)
zplot = (0:2:400)'; if ~isempty(u) && isfield(u, 'z'), zplot = u.z(:); end
cpt = @(c, f) card_at_depth(c, f, zplot + zw)/1000;
zmin = 7; zmax = 350; if ~isempty(u) && isfield(u, 'zmin'), zmin = u.zmin; zmax = u.zmax; end
in = zplot >= zmin & zplot <= zmax;
haslove = isfield(S, 'love') && ~isempty(S.love) && isstruct(S.love);
hasxi = ~isempty(u) && isfield(u, 'xi_mean');
hasan = isfield(S, 'rayleigh_an') && ~isempty(S.rayleigh_an) && isstruct(S.rayleigh_an);
nan_ = 0; if hasan, nan_ = numel(S.rayleigh_an); end
np = 2 + hasxi + haslove + nan_;
fig = figure('visible', 'off', 'position', [50 50 560*np 620]); ip = 0;
band = @(lo, hi, zz, col) fill([lo; flipud(hi)], [zz; flipud(zz)], col, 'edgecolor', 'none');     % profile: x = value, y = depth
bandp = @(lo, hi, pp, col) fill([pp; flipud(pp)], [lo; flipud(hi)], col, 'edgecolor', 'none');   % dispersion: x = period, y = c
% V_SV
ip = ip + 1; subplot(1, np, ip); hold on; box on;
if ~isempty(u) && isfield(u, 'vsv_p05')
    band(u.vsv_p05(in), u.vsv_p95(in), zplot(in), [0.80 0.88 1]);
    band(u.vsv_p16(in), u.vsv_p84(in), zplot(in), [0.55 0.70 0.95]);
end
h = plot(cpt(S.card_true, 'vsv'), zplot, 'r-', 'linewidth', 2); lg = {'true (PA5)'};
h(end+1) = plot(cpt(S.card_start, 'vsv'), zplot, 'g-', 'linewidth', 1.5); lg{end+1} = 'start';
h(end+1) = plot(cpt(S.card_final, 'vsv'), zplot, 'b-', 'linewidth', 2); lg{end+1} = 'step-1 model (reference)';
set(gca, 'ydir', 'reverse'); ylim([0 400]); xlim([3.8 5]); grid on;
xlabel('V_{SV} (km/s)'); ylabel('Depth below seafloor (km)'); legend(h, lg, 'location', 'southwest');
m_ = 'step 1'; if isfield(S, 'method'), m_ = S.method; end
esc_ = @(x) strrep(x, '_', '\_');                 % (gnuplot ignores interpreter 'none')
title({sprintf('%s (%s) -> %s', esc_(title_tag), esc_(m_), esc_(S.opt.s1_final)), 'V_{SV} (shaded: 5-95 %, 16-84 %)'});
% xi
if hasxi
    ip = ip + 1; subplot(1, np, ip); hold on; box on;
    band(u.xi_p05(in), u.xi_p95(in), zplot(in), [0.80 0.88 1]); band(u.xi_p16(in), u.xi_p84(in), zplot(in), [0.55 0.70 0.95]);
    h = plot((cpt(S.card_true, 'vsh')./cpt(S.card_true, 'vsv')).^2, zplot, 'r-', 'linewidth', 2);
    h(2) = plot((cpt(S.card_final, 'vsh')./cpt(S.card_final, 'vsv')).^2, zplot, 'b-', 'linewidth', 2);
    plot([1 1], [0 400], 'k:'); set(gca, 'ydir', 'reverse'); ylim([0 400]); xlim([0.95 1.12]); grid on;
    xlabel('\xi = (V_{SH}/V_{SV})^2'); legend(h, {'true (PA5)', 'step-1 model'}, 'location', 'southeast'); title('\xi');
end
% Rayleigh fundamental-mode fit
ip = ip + 1; subplot(1, np, ip); hold on; box on;
P = S.periods(:);
if ~isempty(u) && isfield(u, 'c_p05')
    bandp(u.c_p05(:), u.c_p95(:), P, [0.80 0.88 1]); bandp(u.c_p16(:), u.c_p84(:), P, [0.55 0.70 0.95]);
end
h = errorbar(P, S.cobs, 2*S.cstd, 'ko'); lg = {'data \pm 2\sigma'};
h(end+1) = plot(P, S.cstart, 'g-', 'linewidth', 1.5); lg{end+1} = 'start';
h(end+1) = plot(P, S.cpre, 'b-', 'linewidth', 1.5); lg{end+1} = 'step-1 model (MINEOS)';
grid on; xlabel('Period (s)'); ylabel('Rayleigh phase velocity, branch 0 (km/s)'); legend(h, lg, 'location', 'southeast');
chi = mean(((S.cobs(:) - S.cpre(:))./S.cstd(:)).^2);
title(sprintf('Rayleigh fit: reduced \\chi^2 %.2f (%d periods)', chi, numel(P)));
% Love fit
if haslove
    L = S.love; ip = ip + 1; subplot(1, np, ip); hold on; box on;
    if isfield(u, 'cL_p05'), bandp(u.cL_p05(:), u.cL_p95(:), L.periodsL(:), [0.80 0.88 1]); end
    h = errorbar(L.periodsL, L.cobsL, 2*L.cstdL, 'ko'); h(2) = plot(L.periodsL, L.cstartL, 'g-', 'linewidth', 1.5);
    h(3) = plot(L.periodsL, L.cpreL, 'b-', 'linewidth', 1.5); grid on;
    xlabel('Period (s)'); ylabel('Love phase velocity, branch 0 (km/s)');
    legend(h, {'data \pm 2\sigma', 'start', 'step-1 model'}, 'location', 'southeast');
    title(sprintf('Love fit: reduced \\chi^2 %.2f', mean(((L.cobsL(:) - L.cpreL(:))./L.cstdL(:)).^2)));
end
% ambient-noise Rayleigh sets
if hasan
    for k = 1:numel(S.rayleigh_an)
        X = S.rayleigh_an(k); ip = ip + 1; subplot(1, np, ip); hold on; box on;
        if isfield(X, 'c_p05'), bandp(X.c_p05(:), X.c_p95(:), X.periods(:), [0.80 0.88 1]); end
        h = errorbar(X.periods, X.cobs, 2*X.cstd, 'ko'); h(2) = plot(X.periods, X.cpre, 'b-', 'linewidth', 1.5);
        lg = {'data \pm 2\sigma', 'step-1 model'};
        if isfield(X, 'ctrue'), h(3) = plot(X.periods, X.ctrue, 'r-', 'linewidth', 1.5); lg{3} = 'true (PA5)'; end
        grid on; xlabel('Period (s)'); ylabel(sprintf('Rayleigh branch-%d phase velocity (km/s)', X.branch));
        legend(h, lg, 'location', 'southeast'); title(sprintf('%s', X.name), 'interpreter', 'none');
    end
end

print(fig, '-dpng', '-r110', outfile); close(fig);
end
