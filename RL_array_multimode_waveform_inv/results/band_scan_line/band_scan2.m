% BAND_SCAN  Frequency-continuation diagnostic: are the Love-fundamental groups of
% 2j/2k (and the gaps between ensembles) cycle-related? log L along straight lines
% (in dispersion) between the true model and the ensemble means of 2j and 2k, and
% between the 2k ensemble means, with the updated reference of 2j (accepted full
% update), on the full band and on data low-passed at 40 s and 30 s (cos^2 taper
% to 1.3 fc; data and operator filtered alike, nuisance point refitted on the same
% band by ngn Gauss-Newton steps from the reference fit). If the barriers between
% groups vanish at long periods, frequency continuation in the burn-in can merge them.
addpath('functions');
S = load('setup_line2j.mat'); U = load('refupd_line2j.mat'); U = U.U; Pu = load(U.prepfile);
[rec, cfg] = apply_reference(S.rec, S.cfg, Pu.P, S.Tdisp, S.fb); mc = S.mc; nm = S.nm;
Tdisp = S.Tdisp; fb = S.fb; lin0 = U.lin0; ngn = str2double(getenv_def('NGN', '4'));
P = struct('name', {'truth'}, 'CL', {S.CtrueL}, 'CR', {S.CtrueR});
sig = []; rho = [];
for t = {'line2j', 'line2k'}
    for i = 1:4
        C = load(sprintf('chain_%s_%02d.mat', t{1}, i)); sv = C.sv;
        P(end+1) = struct('name', sprintf('%s_E%d', strrep(t{1}, 'line', ''), i), 'CL', mean(sv.CL, 3), 'CR', mean(sv.CR, 3)); %#ok<SAGROW>
        if strcmp(t{1}, 'line2j'), sig = [sig; sv.sig]; rho = [rho; sv.rho]; end %#ok<AGROW>
    end
end
sig = median(sig, 1); rho = median(rho, 1);
[~, i15] = min(Tdisp);
fprintf('Love fundamental at %.0f s vs truth (%%) / Love 1 / Rayleigh 0 at the longest period:\n', Tdisp(i15));
[~, iL] = max(Tdisp);
for i = 1:numel(P)
    fprintf('  %-8s L0 %+6.2f  L1 %+6.2f  R0(%3.0f s) %+6.2f\n', P(i).name, 100*(P(i).CL(i15,1)/S.CtrueL(i15,1) - 1), ...
        100*(P(i).CL(i15,2)/S.CtrueL(i15,2) - 1), Tdisp(iL), 100*(P(i).CR(iL,1)/S.CtrueR(iL,1) - 1));
end
fk = min((0:cfg.N-1)', cfg.N - (0:cfg.N-1)') / (cfg.N*cfg.dt);
bands = [0 40 30]; LPs = cell(1, 3);
for b = 1:3
    if bands(b) == 0, LPs{b} = ones(cfg.N, 1);
    else, fc = 1/bands(b); LPs{b} = cos(min(max((fk - fc)/(0.3*fc), 0), 1)*pi/2).^2; end
end
pairs = [ones(8, 1), (2:9)'];                           % truth -> 2j E1-4, 2k E1-4
for i = 6:8, for j = i+1:9, pairs(end+1, :) = [i j]; end, end   %#ok<SAGROW> 2k - 2k
t = (-0.2:0.1:1.2)'; nt = numel(t);
R = struct('t', t, 'bands', bands, 'pairs', pairs, 'names', {{P.name}}, 'L', NaN(nt, size(pairs, 1), 3));
tic;
kk = 1:size(pairs, 1); if ~isempty(getenv('PAIRS')), kk = str2num(getenv('PAIRS')); end
for k = kk
    A = P(pairs(k, 1)); B = P(pairs(k, 2));
    for q = 1:nt
        CL = (1 - t(q))*A.CL + t(q)*B.CL; CR = (1 - t(q))*A.CR + t(q)*B.CR;
        Cf = {disp_to_band(CL, Tdisp, fb), disp_to_band(CR, Tdisp, fb)};
        for b = 1:3, R.L(q, k, b) = band_L(rec, Cf, lin0, cfg, sig, rho, mc, nm, LPs{b}, ngn); end
    end
    i0 = find(abs(t) < 1e-9); i1 = find(abs(t - 1) < 1e-9); in = t > 0 & t < 1;
    fprintf('%-8s -> %-8s', A.name, B.name);
    for b = 1:3
        Lb = R.L(:, k, b); bar = min(Lb(in)) - min(Lb([i0 i1])); [~, im] = max(Lb);
        fprintf(' | %2ds: L(1)-L(0) %8.1f  max at t=%4.1f  barrier %7.1f', bands(b), Lb(i1) - Lb(i0), t(im), bar);
    end
    fprintf('   (%.0f s)\n', toc);
    save(sprintf('band_scan_ngn%d.mat', ngn), '-struct', 'R');
end
