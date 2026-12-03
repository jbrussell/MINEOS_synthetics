function out = run_disp_inv(CLd, CRd, sig, cfg, mc, Tdisp, fb, nm, zplot, nit, burn, thin, seed, w)
% out = run_disp_inv(CLd, CRd, sig, cfg, mc, Tdisp, fb, nm, zplot, nit, burn, thin, seed, w)
%
% Dispersion-only rjMcMC (diagnostic): the same model space, prior,
% proposals and MINEOS linearization as the waveform inversion
% (lr_common.m: B-spline Vsv and xi, kx <= kv, bottom tied to the
% reference), with a Gaussian likelihood on phase velocities instead of
% the waveforms:
%       log L = -1/2 sum ((C(m) - C_data) / (sig * C_data))^2
% over the Love and Rayleigh branches 0..nm-1 at the periods Tdisp where
% the reference has the branch (cfg.need), weighted by w = [wL wR]
% (default [1 1]; 0 drops a wave type). The optional priors of mc
% (smoothness, Vsv toward the reference, xi toward xi_ref_mean;
% lr_common 'logprior') enter the acceptance ratio.
%
% CLd, CRd : [numel(Tdisp) x nm] data phase velocities (km/s)
% sig      : relative standard deviation (e.g. 0.0025 = 0.25%), or a cell
%            {sigL, sigR} of [numel(Tdisp) x nm] (or [numel(Tdisp) x 1])
%            relative standard deviations per period (and branch)
% nit, burn, thin, seed : iterations, burn-in, thinning, random seed
% out      : vsv, vsh, xi [numel(zplot) x nsave], kv, kx, L (trace),
%            CL, CR [numel(Tdisp) x nm x nsave], acc (accepted fraction),
%            lam [nsave x ng] (noise multipliers per data group; default
%            groups [Love Rayleigh]; 1 unless mc.disp_noise_hier),
%            chi2 [nsave x ng] (with the given errors)
% Data groups (optional mc.disp_groups = {gL, gR}, integer arrays of the
% size of CLd and CRd, values 1..ng): each group has its own sampled error
% multiplier (range: row g of mc.disp_noise_range [ng x 2], or one [1 x 2]
% row for all); default gL = 1, gR = 2 (one multiplier per wave type). Used
% by D1_step1_Bayesian_disp.m for separate ambient-noise Rayleigh sets.
if nargin < 14 || isempty(w), w = [1 1]; end
rng(seed);
need = cfg.need;
okL = need & isfinite(CLd); okR = need & isfinite(CRd);
if iscell(sig), sL = sig{1} .* ones(size(CLd)); sR = sig{2} .* ones(size(CRd));
else, sL = sig * ones(size(CLd)); sR = sig * ones(size(CRd)); end
okL = okL & isfinite(sL) & sL > 0; okR = okR & isfinite(sR) & sR > 0;
% chi^2 per data group (with the weights w); hierarchical noise
% (mc.disp_noise_hier): the errors of each data group are multiplied by a
% sampled factor lam(wv) (log-uniform hyperprior on mc.disp_noise_range,
% default [0.1 10]), and the likelihood includes its normalization
% -N_wv log(lam(wv)); otherwise lam = 1 and the likelihood is as before.
gL = ones(size(CLd)); gR = 2*ones(size(CRd));
if isfield(mc, 'disp_groups') && ~isempty(mc.disp_groups)
    gL = mc.disp_groups{1} .* ones(size(CLd)); gR = mc.disp_groups{2} .* ones(size(CRd));
end
ng = max([2; gL(:); gR(:)]);
iLg = cell(1, ng); iRg = iLg;
for g_ = 1:ng, iLg{g_} = find(okL & gL == g_); iRg{g_} = find(okR & gR == g_); end
chi = @(S) chi_groups(S, CLd, CRd, sL, sR, iLg, iRg, w);
nwv = cellfun(@numel, iLg)*(w(1) > 0) + cellfun(@numel, iRg)*(w(2) > 0);
nh_ = isfield(mc, 'disp_noise_hier') && ~isempty(mc.disp_noise_hier) && mc.disp_noise_hier;
% range per group: mc.disp_noise_range [1 x 2] (all) or [ng x 2] (row g; e.g. [1 1] =
% that multiplier fixed at 1)
nrg = repmat([0.1 10], ng, 1);
if isfield(mc, 'disp_noise_range') && numel(mc.disp_noise_range) == 2, nrg = repmat(mc.disp_noise_range(:)', ng, 1); end
if isfield(mc, 'disp_noise_range') && size(mc.disp_noise_range, 2) == 2 && size(mc.disp_noise_range, 1) == ng, nrg = mc.disp_noise_range; end
Lfun = @(c, lam) -0.5*sum(c ./ lam.^2) - nh_*sum(nwv .* log(lam));
lam = ones(1, ng);
if nh_, for wv = find(nwv > 0), lam(wv) = exp(log(nrg(wv, 1)) + (log(nrg(wv, 2)) - log(nrg(wv, 1)))*rand); end, end
while true
    m = lr_common('draw_prior', cfg, mc);
    [S, ok] = lr_common('disp', struct(), m, cfg, Tdisp, fb, nm, 'both');
    if ok, break; end
end
c = chi(S); L = Lfun(c, lam); lp = lr_common('logprior', S.m, cfg, mc);   % smoothness / Vsv / xi priors (mc; 0 if none)
nsave = floor((nit - burn)/thin); k = 0;
out.vsv = zeros(numel(zplot), nsave); out.vsh = out.vsv; out.xi = out.vsv;
out.kv = zeros(nsave, 1); out.kx = out.kv; out.L = zeros(nit, 1);
out.CL = zeros(numel(Tdisp), nm, nsave); out.CR = out.CL; nacc = 0; out.xs = NaN(nsave, 1); out.ss = NaN(nsave, 2);
out.lam = NaN(nsave, ng); out.chi2 = NaN(nsave, ng);
for it = 1:nit
    [mn, okp] = lr_common('propose', S.m, cfg, mc, 1);
    if okp
        [Sn, ok] = lr_common('disp', S, mn, cfg, Tdisp, fb, nm, 'both');
        if ok
            cn = chi(Sn); Ln = Lfun(cn, lam); lpn = lr_common('logprior', mn, cfg, mc);
            if log(rand) < Ln - L + lpn - lp, S = Sn; L = Ln; c = cn; lp = lpn; nacc = nacc + 1; end
        end
    end
    if nh_                                            % noise multipliers (likelihood only; no forward calculation)
        for wv = find(nwv > 0)
            ln = lam; ln(wv) = lam(wv)*exp(0.2*randn);
            if ln(wv) < nrg(wv, 1) || ln(wv) > nrg(wv, 2), continue; end
            Lt = Lfun(c, ln); if log(rand) < Lt - L, lam = ln; L = Lt; end
        end
    end
    if ((isfield(mc, 'xi_ref_hier') && mc.xi_ref_hier) || (isfield(mc, 'smooth_hier') && mc.smooth_hier)), [S.m, lp] = lr_common('hyper', S.m, cfg, mc); end
    out.L(it) = L;
    if it > burn && mod(it - burn, thin) == 0
        k = k + 1;
        v = lr_common('profiles', S, zplot, cfg);
        out.vsv(:, k) = v(:, 1); out.vsh(:, k) = v(:, 2); out.xi(:, k) = v(:, 3);
        out.kv(k) = numel(S.m.V.zc); out.kx(k) = numel(S.m.X.zc);
        if isfield(S.m, 'xs'), out.xs(k) = S.m.xs; end
        if isfield(S.m, 'ss'), out.ss(k, :) = S.m.ss; end
        out.CL(:, :, k) = S.CL; out.CR(:, :, k) = S.CR; out.lam(k, :) = lam; out.chi2(k, :) = c;
    end
end
out.acc = nacc/nit;
end

function c = chi_groups(S, CLd, CRd, sL, sR, iLg, iRg, w)
% chi^2 per data group (weights w = [wL wR])
c = zeros(1, numel(iLg));
for g = 1:numel(iLg)
    i = iLg{g}; j = iRg{g};
    c(g) = w(1)*sum(((S.CL(i) - CLd(i)) ./ (sL(i).*CLd(i))).^2) + w(2)*sum(((S.CR(j) - CRd(j)) ./ (sR(j).*CRd(j))).^2);
end
end
