Trade-off of the Love-fundamental time shift tau with shallow Vsh and xi in line2p10 (tau free),
with line2g10 (tau fixed at the truth) for comparison. tau_trade.m extracts per-sample values from the
chains; plot_tau_trade.m draws tau_tradeoff_line2p10.png.
- tau error = posterior tau_0(w) of the Love record at 16 s minus the true path delay relative to the
  UPDATED reference (Del0 (1/C_true - 1/C_ref,new)); the setup's pd.true_delay is relative to the step-1
  reference and is not the right truth after the reference update.
- Love c error at 16 s is measured against the linearized forward model's value for the TRUE structure
  (final linearization): that is itself 0.74 % fast vs exact MINEOS in line2p10 (0.56 % in line2g10).
Results (line2p10):
- every ensemble puts the Love fundamental early at the array centre: tau error -3 to -23 s at 16 s
  (ensemble means), -2.5 to -4 s at 30 s.
- shallow xi and Vsh (7-60 km) go with tau: correlation 0.55 / 0.45 between ensemble means, 0.33 / 0.37
  among samples within an ensemble; about +0.012 in xi per +10 s of tau. Samples with tau near the
  truth (ensemble 8's cluster at -5..0 s) have shallow xi within 0.01 of the truth.
- shallow xi also goes with the Love velocity at 16 s (-0.60 between ensembles, -0.43 within), and so
  it does in line2g10 with tau fixed (-0.77): the xi / Love-velocity trade-off is there in both, tau
  freedom adds a second, separate one (tau vs Love c within ensembles: -0.04).
- why lower shallow Vsh goes with a FASTER Love "fundamental" at 16 s (love_decomp.m, plot_love_kern.m,
  love_kernels_line2p10.png): the true model has a fast lid (Vsh 4.84 km/s to ~63 km) over a strong
  low-velocity zone (~4.3 km/s, ~65-160 km). At 16-30 s the slowest Love branch (branch 0, labelled the
  fundamental) is the wave trapped in the LVZ: its Vsh kernel peaks at ~130 km, centroid ~110 km, only
  21-30 % of it above 60 km (final linearization). The lid-guided wave is branch 1 (kernel peak ~12 km,
  55 % above 60 km at 16 s). Decomposing the linearized branch-0 change at 16 s (ensemble mean - true):
  7-60 km Vsh contributes -0.5 to -0.9 %, 100-400 km Vsh +0.4 to +1.5 % (the ensembles have Vsh 1-3 %
  too fast at 120-200 km), Vsv/rho/Vp under 0.02 %. So the ensembles trade a slower lid against a faster
  LVZ; the faster branch-0 velocity comes from the LVZ, not the lid.
- the linearization error of the true model (branch 0, 16 s: +0.74 %) fits this: the LVZ-trapped mode's
  kernel depends strongly on the lid/LVZ contrast, which the smoothed (mean) reference does not have;
  the 16 s kernel above 15 km went 0.012 -> 0.040 and at 100-150 km 0.443 -> 0.367 between the step-1
  and the updated reference.
