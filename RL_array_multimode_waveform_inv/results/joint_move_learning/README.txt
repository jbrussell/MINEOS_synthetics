Joint Vsv + xi move (functions/joint_move.m): what is learned, shown for ensemble 1 of line2g_s1R_taudj_sx_jb2_rs
==================================================================================================================
Sources: the end of the first burn-in (chain_*_01_burn.mat, it 750) and copies of the sampler's own checkpoints
(every 25 iterations) taken while the second burn-in (after the restart, pt_restart_joint 'carry') ran.
Script plot_joint_learning.m (diagnostics only; from commit f86aa95 on, every decomposition is also kept in
jc.csnap / jc.hsnap).

joint_hessian_*.png  rows: burn-in 1 it 750; burn-in 2 it 150; burn-in 2 it 300. Columns: the curvature -H of
  the log-posterior in 5 hat functions per parameter (V1-V5, xi1-xi5 at 0, 87, 175, 262, 350 km), normalized by
  its diagonal (white: basis functions with no effect, e.g. xi below the deepest xi node); eigenvalues mu of -H
  (red dashed: the cut 1e-9 max mu below which directions are dropped); the 3 flattest kept directions as
  1-sigma proposals (step x Laplace width) in Vsv and xi.
joint_cov_*.png  the 900 buffered states (3 coolest temperatures, last 300 iterations each) and the 4 leading
  covariance eigenvectors as 1-sigma proposals, end of burn-in 1 and burn-in 2 it 400.
joint_history_*.png  covariance eigenvalues, adapted steps, window acceptance and Hessian eigenvalue range
  (labels: log-posterior of the T = 1 state) through both burn-ins (burn-in 2 offset by 750).

Finding: the Hessian taken at burn-in 2 it 150 was computed at a state still far from the maximum (log-posterior
41,699 vs 62,392 at the end of burn-in 1 and 60,664 at it 300; the restart resets the states). Two of its kept
directions had mu ~ 1 (barely above the 1e-9 cut) and Laplace widths 55 and 230 scaled units: 1-sigma proposals
of +-13 km/s in deep Vsv and +-19 in deep xi, always outside the prior bounds, i.e. wasted (rejected) proposals
from it 150 to 300. They do not bias the sampler (rejected, symmetric) and were replaced at it 300 (widths
0.009-1.3), but they cost acceptance and pushed the shared hess step up (2.9 -> 20.3). Other ensembles show the
same at it 150 (widest 20-170 scaled units).

Fix (commit after 615230a): joint_wcap (default 0.1). No joint proposal has a standard deviation above 0.1 of the
amplitude at which its direction spans the prior range (Vsv 4-5 km/s, xi 0.85-1.15), i.e. at most about 0.1 km/s
in Vsv or 0.03 in xi; the Hessian Laplace widths are capped the same way when learned (log line: 'N capped').
Test on the burn-in 2 it-150 state above (3000 proposals at T = 1 with the learned steps): without the cap 11 %
of proposals fell outside the prior bounds, 95th percentile |dVsv| 3.86 km/s and |dxi| 0.054; with it all inside,
0.070 km/s and 0.021; medians nearly unchanged (0.013 -> 0.008 km/s). The capped widths of that Hessian:
234 and 55 -> about 8 scaled units; the other directions unchanged.

joint_hsnap_line2g_x03_taudj_sx_jb2_rs_wc_01.png (plot_hsnap.m, from jc.hsnap): Hessians of ensemble 1 of the
capped jb2 restart run at burn-in 1 it 150 and 750 and burn-in 2 it 150 and 300; directions at their capped
Laplace widths (step 1). Widest 5-6.6 scaled units throughout; the second-burn-in it-150 Hessian has no
near-null directions here.
