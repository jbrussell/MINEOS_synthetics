% Vsv + xi trade-off at the nomelt2g_x03_taudj_sx end states, from the local
% Hessian of the log-posterior (5 hat functions of depth each for Vsv and xi,
% central differences): the cheapest way to raise the Moho-60 km mean xi by
% 0.01 when (a) the rest of xi AND Vsv may adjust and (b) only the rest of xi
% may adjust (Vsv fixed). Quadratic (Laplace) approximation about each state.
graphics_toolkit('gnuplot');
ens = [1 4 5 8]; col = {[0 0.45 0.74], [0.85 0.33 0.1], [0.47 0.67 0.19], [0.49 0.18 0.56]};
figure('visible', 'off', 'position', [0 0 1250 600]);
for q = 1:numel(ens)
  e = ens(q); load(sprintf('hess_tradeoff_%02d.mat', e)); nb = size(jc.Bz, 2); z = jc.zg;
  A = -(jc.H + jc.H')/2; iv = 1:nb; ix = nb+1:2*nb;
  w = zeros(2*nb, 1); w(ix) = mean(jc.Bz(z < 60, :), 1)';      % Moho-60 km mean xi = w' c
  P = pinv(A, 1e-7*norm(A)); c = P*w / (w'*P*w) * 0.01;        % (a) min c'Ac/2 s.t. w'c = 0.01
  Ax = A(ix, ix); Px = pinv(Ax, 1e-7*norm(Ax)); wx = w(ix);
  cfx = zeros(2*nb, 1); cfx(ix) = Px*wx / (wx'*Px*wx) * 0.01; % (b) Vsv fixed
  ca = 0.5*c'*A*c; cb = 0.5*cfx'*A*cfx;
  dx = jc.Bz*c(ix); dv = jc.Bz*c(iv); dxf = jc.Bz*cfx(ix);
  bd = z >= 160 & z < 250;
  printf('ensemble %d: Moho-60 km xi +0.01 costs %.1f log units with Vsv adjusting (deep 160-250 xi %+.4f, Vsv %+.4f..%+.4f km/s), %.1f with Vsv fixed (deep xi %+.4f)\n', ...
         e, ca, mean(dx(bd)), min(dv), max(dv), cb, mean(dxf(bd)));
  subplot(1, 2, 1); hold on; plot(dx, z, '-', 'color', col{q}, 'linewidth', 3); plot(dxf, z, '--', 'color', col{q}, 'linewidth', 1.5);
  subplot(1, 2, 2); hold on; plot(dv, z, '-', 'color', col{q}, 'linewidth', 3);
  lab{2*q-1} = sprintf('ens %d, Vsv adjusts: cost %.0f', e, ca); lab{2*q} = sprintf('ens %d, Vsv fixed: cost %.0f', e, cb);
end
subplot(1,2,1); set(gca, 'ydir', 'reverse'); grid on; ylim([0 350]); xlim([-0.08 0.08]); xlabel('\Delta\xi'); ylabel('depth (km)');
title('cheapest \xi change raising the Moho-60 km mean \xi by 0.01'); legend(lab, 'location', 'southwest', 'fontsize', 8);
subplot(1,2,2); set(gca, 'ydir', 'reverse'); grid on; ylim([0 350]); xlabel('\DeltaVsv (km/s)'); ylabel('depth (km)');
title('Vsv change that goes with it (solid curves at left)');
print('-dpng', '-r110', 'hess_tradeoff.png');
