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
- open: lower shallow Vsh goes with a FASTER linearized Love c at 16 s, which the Vsh kernels alone do
  not explain (crust fixed); not tracked down yet.
