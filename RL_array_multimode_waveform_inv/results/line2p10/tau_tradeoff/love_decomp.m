function love_decomp(W, tag)
% decompose the linearized Love-fundamental velocity change at 16 s (sample - true) by parameter and depth
addpath(fullfile(W, '../run_MINEOS/shims')); addpath(fullfile(W, 'functions'));
old = cd(W);
U = load(['setup_' tag '.mat']); P0 = load(U.opt.prepfile); P0 = P0.P;
u = load(['refupd_' tag '.mat']); u = u.U; Pu = load(u.prepfile); Pu = Pu.P;
[~, cfg] = apply_reference(U.rec, U.cfg, Pu, U.Tdisp, U.fb); L = cfg.lin; cd(old);
z = L.z(:); fprintf('lin nodes: %d, z %.1f..%.1f km below seafloor; cfg.zmin %.1f zmax %.1f; zw %.2f\n', numel(z), z(1), z(end), cfg.zmin, cfg.zmax, cfg.zw);
fprintf('node spacing near top: %s\n', mat2str(z(1:10)', 3));
ct = @(f) card_at_depth(P0.card_true, f, z + cfg.zw)/1000;
T.vsv = ct('vsv'); T.vsh = ct('vsh');
[CLt] = mineos_lin_disp(L, T.vsv, T.vsh, [], 'love');
fprintf('true model at top nodes vsv %s\n                    vsh %s\nref  vsv0 %s\n     vsh0 %s\n', mat2str(T.vsv(1:8)',3), mat2str(T.vsh(1:8)',3), mat2str(L.vsv0(1:8)',3), mat2str(L.vsh0(1:8)',3));
k = 1; n = 1;   % 16 s, Love fundamental
K = L.KL{n}; f = {'vsv','vsh','vpv','vph','rho','eta'};
fprintf('Love fund 16 s kernel (per km/s) by node depth:\n z    '); fprintf('%6.1f', z(1:14)); fprintf('\n');
for i = 1:5, fprintf(' %-4s', f{i}); fprintf('%6.3f', K.(f{i})(k, 1:14)); fprintf('\n'); end
bins = [0 8; 8 15; 15 30; 30 60; 60 100; 100 400];
P = load(fullfile(W, ['figs_' tag '/posterior_summary_' tag '.mat'])); zp = P.P.z(:);
for e = 1:10
  C = load(fullfile(W, sprintf('chain_%s_%02d.mat', tag, e))); sv = C.sv;
  vsv = interp1(zp, mean(sv.vsv, 2), z, 'linear', 'extrap'); vsh = interp1(zp, mean(sv.vsh, 2), z, 'linear', 'extrap');
  CLm = mineos_lin_disp(L, vsv, vsh, [], 'love');
  X  = struct('vsv', vsv, 'vsh', vsh, 'vpv', L.rpv.*vsv, 'vph', L.rph.*vsh, 'rho', L.rrho.*vsv);
  XT = struct('vsv', T.vsv, 'vsh', T.vsh, 'vpv', L.rpv.*T.vsv, 'vph', L.rph.*T.vsh, 'rho', L.rrho.*T.vsv);
  fprintf('ens %2d: dCL16 %+.2f%% (chain %+.2f%%) | by param (%%):', e, 100*(CLm(k,n)/CLt(k,n)-1), 100*(mean(sv.CL(k,n,:))/CLt(k,n)-1));
  for i = 1:5, c = K.(f{i})(k,:) * (X.(f{i}) - XT.(f{i})); fprintf(' %s %+.2f', f{i}, 100*c/CLt(k,n)); end
  fprintf(' | vsh+vph by depth:');
  for b = 1:size(bins,1), ii = z >= bins(b,1) & z < bins(b,2); c = K.vsh(k,ii)*(X.vsh(ii)-XT.vsh(ii)) + K.vph(k,ii)*(X.vph(ii)-XT.vph(ii)); fprintf(' %+.2f', 100*c/CLt(k,n)); end
  fprintf('\n');
end
fprintf('depth bins: %s\n', mat2str(bins));
end
