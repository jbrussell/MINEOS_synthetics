function Cx = s2d_predict(cfg, CL, CR, vsv, vsh, eta, which, Cx0)
% Cx = s2d_predict(cfg, CL, CR, vsv, vsh, eta, which, Cx0)
%
% Predicted phase velocities of the step-2 dispersion data sets cfg.s2d
% (s2d_setup.m) for a model: {nset} of [numel(T) x 1] (km/s).
%   'interp' sets: the branch at the dispersion nodes cfg.Tdisp (CL or CR),
%                  pchip in log period
%   'own' sets   : their own linearized MINEOS dispersion (set.lin) for the
%                  model's vsv, vsh (and eta) at the nodes of cfg.lin
% which = 'love': only the Love sets are recomputed, the Rayleigh ones are
% taken from Cx0 (the previous state), as CR in lr_common 'disp'.
D = cfg.s2d; Cx = cell(1, numel(D));
if nargin < 8, Cx0 = {}; end
lt = log(cfg.Tdisp(:));
for k = 1:numel(D)
    if strcmp(which, 'love') && D(k).wave == 2 && numel(Cx0) >= k && ~isempty(Cx0{k})
        Cx{k} = Cx0{k}; continue
    end
    if strcmp(D(k).mode, 'interp')
        if D(k).wave == 1, C = CL; else, C = CR; end
        Cx{k} = interp1(lt, C(:, D(k).branch + 1), log(D(k).T(:)), 'pchip');
    else
        if D(k).wave == 1
            Cx{k} = mineos_lin_disp(D(k).lin, vsv, vsh, eta, 'love');
        else
            [~, Cx{k}] = mineos_lin_disp(D(k).lin, vsv, vsh, eta, 'rayleigh');
        end
        Cx{k} = Cx{k}(:);
    end
end
end
