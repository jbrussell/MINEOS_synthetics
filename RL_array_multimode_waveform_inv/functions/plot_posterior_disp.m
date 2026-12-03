function fig = plot_posterior_disp(P, outfile, nfine, mode, fc)
% fig = plot_posterior_disp(P, outfile, nfine, mode, fc)
%
% Posterior probability fields of the Love (top row) and Rayleigh (bottom
% row) phase velocities of every mode branch (columns), in the style of the
% Vsv/Vsh/xi fields of plot_posterior_pdf.m (P from
% write_posterior_summary.m, which keeps the dispersion of every pooled
% T = 1 sample in P.samples.CL / .CR).
%
% mode = 'anomaly' (default): plotted as the anomaly relative to the
% reference (step-1) dispersion, 100 (c / c_ref - 1) %, so the posterior
% spread is visible for the fundamental mode and the overtones alike (the
% posterior median is the baseline when there is no reference);
% 'absolute': the phase velocity c (km/s), with the reference curve. Each sampled dispersion curve is
% interpolated linearly in log period onto nfine periods (default 80)
% between the shortest and longest period at which the data constrain the
% branch (P.disp.<L|R>.need); at each period the histogram of the samples,
% smoothed by a Gaussian of 1.5 bins, is normalized to its maximum. Lines:
% 68 % and 95 % intervals, mean, median, true dispersion (synthetic tests)
% and the reference; dots: the periods of the dispersion grid.
% fc (optional; opt.fc / cfg.fc, one band or [Love; Rayleigh], Hz): periods
% outside each wave type's waveform band (1/f4 .. 1/f1, where its band-pass
% taper is zero) are shaded grey with the probability field faded: there the
% dispersion is a prediction of the sampled structure, not fitted to data;
% dotted lines mark the edges of the full-weight band (1/f3 .. 1/f2).
% Dispersion data sets of the joint term (P.disp.sets; s2d_setup.m) are drawn in
% the panel of their wave type and branch: data +- 2 sd (blue circles), and for
% sets with their own periods (e.g. ambient noise far below the waveform band)
% the field and lines of the sampled predictions as a separate segment, not
% joined to the waveform periods: the period axis is broken (// marks) and the
% segment drawn next to them, not at its true distance in log period.
% Called by sub_plot_results.m (fig11_posterior_dispersion.png, anomaly;
% fig11b_posterior_dispersion_abs.png, absolute).
if nargin < 3 || isempty(nfine), nfine = 80; end
if nargin < 4 || isempty(mode), mode = 'anomaly'; end
if nargin < 5, fc = []; end
abs_ = strcmpi(mode, 'absolute');
wl = 'LR'; wn = {'Love', 'Rayleigh'};
T = P.disp.T(:);
nmo = size(P.samples.CL, 2);
cm = pdf_cmap(256); cb_ = [0 0.3 0.95];
fig = numbered_figure(1110 + abs_, 'position', [50 50 max(900, 380*nmo) 900], 'color', 'w');
for wv = 1:2
    D = P.disp.(wl(wv)); C = P.samples.(['C' wl(wv)]);         % nT x nmo x ns
    for n = 1:nmo
        ax = subplot(2, nmo, (wv - 1)*nmo + n); hold on; box on;
        ip = find(D.need(:, n));
        if numel(ip) < 2
            axis off; text(0.5, 0.5, sprintf('%s mode %d: not constrained', wn{wv}, n - 1), ...
                'horizontalalignment', 'center'); continue
        end
        Tn = T(ip); X = squeeze(C(ip, n, :));                  % nper x ns
        if size(X, 1) == 1, X = X'; end
        cref = D.ref(ip, n);
        if any(~isfinite(cref)), cref = median(X, 2); rlab = 'posterior median'; else, rlab = 'reference (step 1)'; end
        if abs_                                                 % absolute (km/s)
            A = X; At = D.true(ip, n); Aref = cref;
        else                                                    % anomaly (%)
            A = 100*(X ./ cref - 1); At = 100*(D.true(ip, n) ./ cref - 1); Aref = 0*cref;
        end
        % dispersion data sets of the joint term for this wave type and branch
        % (P.disp.sets; e.g. ambient noise at periods far below the waveform band):
        % sets with their own periods get their own probability field (segment),
        % drawn without joining it to the waveform periods; all sets: data +- 2 sd
        sg = {};                                                % extra segments {Tn, A, At, Aref}
        dat = zeros(0, 4);                                      % [T, value, 2 sd, segment] (plot units)
        if isfield(P.disp, 'sets')
            for q = find([P.disp.sets.wave] == wv & [P.disp.sets.branch] == n - 1)
                d = P.disp.sets(q); cr = d.ref(:);
                if any(~isfinite(cr)), cr = median(d.samples, 2); end
                if abs_, a = d.samples; at = d.true(:); ar = cr; v = d.c(:); e2 = 2*d.sd(:);
                else, a = 100*(d.samples ./ cr - 1); at = 100*(d.true(:) ./ cr - 1); ar = 0*cr;
                      v = 100*(d.c(:) ./ cr - 1); e2 = 200*d.sd(:) ./ cr; end
                isg = 0;
                if strcmp(d.mode, 'own'), sg{end+1} = {d.T(:), a, at, ar, d.name}; isg = numel(sg); end %#ok<AGROW>
                dat = [dat; d.T(:) v e2 isg*ones(numel(v), 1)]; %#ok<AGROW>
            end
        end
        % value range over all segments and data
        allA = [prctile_rows(A, 0.5); prctile_rows(A, 99.5); At; Aref];
        for q = 1:numel(sg), allA = [allA; prctile_rows(sg{q}{2}, 0.5); prctile_rows(sg{q}{2}, 99.5); sg{q}{3}; sg{q}{4}]; end %#ok<AGROW>
        if ~isempty(dat), allA = [allA; dat(:, 2) - dat(:, 3); dat(:, 2) + dat(:, 3)]; end
        allA = allA(isfinite(allA)); lo = min(allA); hi = max(allA);
        pad = 0.08*max(hi - lo, 0.05*(1 + 0.01*abs_)); lo = lo - pad; hi = hi + pad;
        nb = 120 + 130*abs_; bw = (hi - lo)/nb; bins = lo + bw*((1:nb)' - 0.5);
        % broken period axis: a segment outside the waveform periods is drawn next to
        % them, separated by a short break (gapw in log10 T), not at its true distance
        gapw = 0.07; sh = zeros(1, numel(sg));
        for q = 1:numel(sg)
            Tq = sg{q}{1};
            if max(Tq) < Tn(1), sh(q) = log10(Tn(1)) - gapw - log10(max(Tq));
            elseif min(Tq) > Tn(end), sh(q) = log10(Tn(end)) + gapw - log10(min(Tq)); end
        end
        shd = zeros(size(dat, 1), 1); shd(dat(:, 4) > 0) = sh(dat(dat(:, 4) > 0, 4));
        lf = linspace(log(Tn(1)), log(Tn(end)), nfine)';
        Af = interp1(log(Tn), A, lf, 'linear');
        H = field_(Af, lo, bw, nb);
        Tf = exp(lf);
        % imagesc needs a uniform x axis: draw in log10(T), label in seconds
        % outside this wave type's band (no waveform data): fade the field
        if ~isempty(fc)
            fw = wave_band(fc, wv); out_ = Tf < 1/fw(4)*(1 - 1e-6) | Tf > 1/fw(1)*(1 + 1e-6);
            H(:, out_) = 0.25*H(:, out_);
        end
        imagesc(log10(Tf), bins, H); colormap(ax, cm); caxis([0 1]); set(gca, 'ydir', 'normal');
        xall = [log10(Tn); log10(dat(:, 1)) + shd]; for q = 1:numel(sg), xall = [xall; log10(sg{q}{1}) + sh(q)]; end %#ok<AGROW>
        xl_ = [min(xall) max(xall)] + [-0.01 0.01];
        for q = 1:numel(sg)                                     % fields of the extra segments (data-constrained: not faded)
            Tq = sg{q}{1};
            if numel(Tq) >= 2
                lq = linspace(log(Tq(1)), log(Tq(end)), max(10, round(nfine/4)))';
                Hq = field_(interp1(log(Tq), sg{q}{2}, lq, 'linear'), lo, bw, nb);
                imagesc(log10(exp(lq)) + sh(q), bins, Hq);
            end
            % gap to the waveform periods: no prediction drawn (the branch may change character there)
            if sh(q) ~= 0                                       % the break: white band with // marks
                if max(Tq) < Tn(1), xb = [log10(max(Tq)) + sh(q), log10(Tn(1))]; else, xb = [log10(Tn(end)), log10(min(Tq)) + sh(q)]; end
                xb = xb + [0.006 -0.006];
                patch(xb([1 2 2 1]), [lo lo hi hi], [1 1 1], 'edgecolor', 'none');
                for yb = [lo hi]
                    for xx = xb, plot(xx + 0.008*[-1 1], yb + 0.025*(hi - lo)*[-1 1], 'k-', 'linewidth', 1); end
                end
            end
        end
        if ~isempty(fc)
            xe = log10(Tn([1 end]))' + [-0.01 0.01];
            for se = [xe(1) log10(1/fw(4)); log10(1/fw(1)) xe(2)]'
                if se(2) > se(1)
                    patch(se([1 2 2 1]), [lo lo hi hi], [0.55 0.55 0.55], 'edgecolor', 'none', 'facealpha', 0.35);
                end
            end
            for te = log10([1/fw(3) 1/fw(2)])
                if te > xe(1) && te < xe(2), plot(te*[1 1], [lo hi], ':', 'color', [0.35 0.35 0.35], 'linewidth', 1); end
            end
            if log10(1/fw(1)) < xe(2) - 0.02
                text(mean([max(log10(1/fw(1)), xe(1)) xe(2)]), hi - 0.04*(hi - lo), 'no data', ...
                    'horizontalalignment', 'center', 'fontsize', 8, 'color', [0.25 0.25 0.25]);
            end
        end
        x = log10(Tn);
        h = []; l = {};
        h(end+1) = plot(x, Aref, '--', 'color', [0.6 0 0.7], 'linewidth', 1.3); l{end+1} = rlab;
        if any(isfinite(At))
            h(end+1) = plot(x, At, '-', 'color', [0 0.65 0], 'linewidth', 2.2); l{end+1} = 'true';
        end
        h(end+1) = plot(x, mean(A, 2), 'k-', 'linewidth', 1.8); l{end+1} = 'mean';
        h(end+1) = plot(x, prctile_rows(A, 50), 'k:', 'linewidth', 1.6); l{end+1} = 'median';
        h(end+1) = plot(x, prctile_rows(A, 16), '-', 'color', cb_, 'linewidth', 1.1); l{end+1} = '68 %';
        plot(x, prctile_rows(A, 84), '-', 'color', cb_, 'linewidth', 1.1);
        h(end+1) = plot(x, prctile_rows(A, 2.5), '--', 'color', cb_, 'linewidth', 1.1); l{end+1} = '95 %';
        plot(x, prctile_rows(A, 97.5), '--', 'color', cb_, 'linewidth', 1.1);
        plot(x, mean(A, 2), 'k.', 'markersize', 10);
        for q = 1:numel(sg)                                     % the extra segments: same line styles
            xq = log10(sg{q}{1}) + sh(q); Aq = sg{q}{2};
            plot(xq, sg{q}{4}, '--', 'color', [0.6 0 0.7], 'linewidth', 1.3);
            if any(isfinite(sg{q}{3})), plot(xq, sg{q}{3}, '-', 'color', [0 0.65 0], 'linewidth', 2.2); end
            plot(xq, mean(Aq, 2), 'k-', 'linewidth', 1.8); plot(xq, mean(Aq, 2), 'k.', 'markersize', 10);
            plot(xq, prctile_rows(Aq, 50), 'k:', 'linewidth', 1.6);
            plot(xq, prctile_rows(Aq, 16), '-', 'color', cb_, 'linewidth', 1.1); plot(xq, prctile_rows(Aq, 84), '-', 'color', cb_, 'linewidth', 1.1);
            plot(xq, prctile_rows(Aq, 2.5), '--', 'color', cb_, 'linewidth', 1.1); plot(xq, prctile_rows(Aq, 97.5), '--', 'color', cb_, 'linewidth', 1.1);
        end
        if ~isempty(dat)                                        % dispersion data +- 2 sd
            xd = log10(dat(:, 1)) + shd;
            for q = 1:size(dat, 1), plot(xd(q)*[1 1], dat(q, 2) + dat(q, 3)*[-1 1], '-', 'color', [0.1 0.1 0.1], 'linewidth', 1.2); end
            h(end+1) = plot(xd, dat(:, 2), 'o', 'color', [0.1 0.1 0.1], 'markerfacecolor', [0.3 0.8 1], 'markersize', 6); l{end+1} = 'dispersion data \pm 2\sigma';
        end
        tk0 = [3 4 5 6 7 8 10 12 15 20 25 30 40 50 60 70 80 100 120 150 200];
        tk = tk0(tk0 >= Tn(1)*0.98 & tk0 <= Tn(end)*1.02); xt = log10(tk);
        for q = 1:numel(sg)                                     % ticks of the shifted segments
            tq = tk0(tk0 >= min(sg{q}{1})*0.98 & tk0 <= max(sg{q}{1})*1.02);
            if sh(q) == 0, tq = tq(tq < Tn(1)*0.98 | tq > Tn(end)*1.02); end
            tk = [tq tk]; xt = [log10(tq) + sh(q) xt]; %#ok<AGROW>
        end
        [xt, io_] = sort(xt); tk = tk(io_);
        set(gca, 'xtick', xt, 'xticklabel', arrayfun(@num2str, tk, 'uniformoutput', false), ...
            'layer', 'top', 'fontsize', 10);
        xlim(xl_); ylim([lo hi]);
        title(sprintf('%s mode %d', wn{wv}, n - 1));
        if n == 1, if abs_, ylabel('c (km/s)'); else, ylabel('c / c_{ref} - 1 (%)'); end, end
        if wv == 2, xlabel('Period (s)'); end
        if wv == 1 && n == 1, legend(h, l, 'location', 'southeast', 'fontsize', 8); end
        if n == nmo && wv == 1
            cbh = colorbar; ylabel(cbh, 'probability (normalized at each period)');
        end
    end
end
annotation('textbox', [0 0.955 1 0.04], 'string', sprintf('Run %s: phase-velocity posterior (%s), %d ensembles, %d samples (T = 1, pooled)', ...
    P.tag, lower(mode), P.nens, P.ns), 'edgecolor', 'none', 'horizontalalignment', 'center', 'fontsize', 11, 'interpreter', 'none');
if nargin >= 2 && ~isempty(outfile)
    save_figure(fig, outfile, 150);
end
end

function H = field_(Af, lo, bw, nb)
% per-column histogram of the curves Af (nfine x ns) in nb bins from lo, width bw,
% smoothed by a Gaussian of 1.5 bins and normalized to each column's maximum
nf = size(Af, 1); H = zeros(nb, nf);
for j = 1:nf
    ib = min(max(floor((Af(j, :) - lo)/bw) + 1, 1), nb);
    H(:, j) = accumarray(ib(:), 1, [nb 1]);
end
g = exp(-0.5*((-5:5)'/1.5).^2); g = g/sum(g);
H = conv2(g, 1, H, 'same');
H = H ./ max(max(H, [], 1), eps);
end

function q = prctile_rows(X, p)
X = sort(X, 2); n = size(X, 2);
pos = 1 + (n - 1)*p/100;
lo = floor(pos); hi = min(lo + 1, n); fr = pos - lo;
q = (1 - fr)*X(:, lo) + fr*X(:, hi);
end

function c = pdf_cmap(n)
% white -> yellow -> orange -> red -> dark red (as plot_posterior_pdf.m)
k = [0 0.15 0.4 0.7 1];
r = [1 1.00 1.00 0.85 0.45];
g = [1 0.95 0.65 0.20 0.00];
b = [1 0.60 0.15 0.10 0.05];
x = linspace(0, 1, n)';
c = [interp1(k, r, x) interp1(k, g, x) interp1(k, b, x)];
end
