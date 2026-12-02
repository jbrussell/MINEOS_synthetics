function K = s2d_kernels_for_prep(D, P)
% K = s2d_kernels_for_prep(D, P)
%
% MINEOS kernels of the 'own' sets of the step-2 dispersion data D
% (s2d_setup.m) for the reference card of the prep structure P
% (CARDS/<P.refid>.card), to store as P.s2d_K (update_reference.m) so that
% every process installs them without rerunning MINEOS (s2d_install.m).
K = {};
if isempty(D), return; end
TY = 'TS';
for k = 1:numel(D)
    if ~strcmp(D(k).mode, 'own'), continue; end
    o = s2d_mineos(P, P.refid, TY(D(k).wave), D(k).branch, D(k).T, true);
    o.wave = D(k).wave; o.branch = D(k).branch; o.T = D(k).T(:);
    K{end+1} = o; %#ok<AGROW>
end
end
