% Local Vsv + xi trade-off (joint_move 'hess') at the end states of nomelt2g_x03_taudj_sx
1;
function L = lpost(m, s, rec, cfg, mc, Tdisp, fb, nm)
  [Sn, ok] = lr_common('disp', s, m, cfg, Tdisp, fb, nm, 'both'); if ~ok, L = -Inf; return; end
  L = 0; for r = 1:numel(rec), [~, Lr] = nuis_relin(rec(r), Sn.Cf{rec(r).wave}, s.lin{r}, cfg, s.sig, s.rho, mc, nm); L = L + Lr; end
  L = L + disp_loglike_s2(Sn, cfg, s.dl) + lr_common('logprior', m, cfg, mc);
end
addpath('../run_MINEOS/shims'); addpath('functions');
tag = 'nomelt2g_x03_taudj_sx'; S = load(['setup_' tag '.mat']);
mc = S.mc; mc.joint_ng = 69; mc.joint_win = 10; mc.joint_step = 1; mc.joint_mode = 'hess';
mc.joint_hess_nb = 5; mc.joint_hess_dL = 50; mc.joint_hess_h = [0.005 0.002];
ens = str2num(getenv('ENS'));
for e = ens
  c = load(sprintf('results/%s/step2/chain_%s_%02d.mat', tag, tag, e), 'st'); st = c.st;
  jc = joint_move('init', S.cfg, mc, 1); t0 = tic;
  jc = joint_move('hess', jc, st, @(m) lpost(m, st, S.rec, S.cfg, mc, S.Tdisp, S.fb, S.nm), S.cfg, mc, 0);
  printf('ensemble %d: %.0f s, mu range %.3g..%.3g\n', e, toc(t0), jc.hhist(end,3), jc.hhist(end,4)); fflush(stdout);
  save('-binary', sprintf('hess_tradeoff_%02d.mat', e), 'jc');
end
