function o = s2d_mineos(P, cardid, TY, branch, T, kernels)
% o = s2d_mineos(P, cardid, TY, branch, T, kernels)
%
% MINEOS phase velocities (and, with kernels = true, kernels) of one mode
% branch of CARDS/<cardid>.card at the periods T (any, e.g. 5 s; the mode
% table is computed up to 1.05/min(T) Hz), serialized with the other MINEOS
% runs of P.mdir (mineos_lock.m). o.c [numel(T) x 1] (km/s), o.K (kernel
% struct of mineos_modes.m) when kernels is true.
maxF = max(P.maxF, ceil(1050/min(T)));        % mHz
mineos_lock(P.mdir, 'acquire');
try
    if kernels, kb = branch; else, kb = []; end
    r = mineos_modes(P.mdir, cardid, TY, branch + 1, maxF, T(:), kb);
    mineos_lock(P.mdir, 'release');
catch err
    mineos_lock(P.mdir, 'release'); rethrow(err);
end
o.c = r.phv(:, branch + 1);
if kernels, o.K = r.K{1}; end
end
