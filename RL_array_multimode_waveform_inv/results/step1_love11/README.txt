Step 1 (D1_step1_Bayesian_disp.m) with Love ambient-noise data and xi sampled (opt.s1b_love)
Data: the usual step-1 Rayleigh branch 0 (24 periods 20-150 s, 0.25 %, noise seed 1) + Love branch 0 at 11 periods
5-7 s evenly spaced in frequency (1./linspace(1/7, 1/5, 11)), synthetic from PA5 (pa5_5km), 0.5 % errors and noise
(seed 1). 4 chains, 10 000 iterations (5 000 burn-in), 2 re-linearizations. Run script: queue_s1L11.sh.
Variants:
  h   : xi prior toward 1 as in D3 (xi_ref_hier, strength sampled on [0.005 0.2]); Love error multiplier sampled
  f1  : as h, Love error multiplier fixed at 1 (s1b_love.range = [1 1])
  x03 : fixed xi prior strength xi_ref_sig = 0.03 (xi_ref_hier false); Love multiplier sampled
Results (Love reduced chi^2: start model 3.4):
          Love chi^2  Love mult.  xi 10 km [p95]   Vsv / Vsh at 10 km   Vsv / Vsh at 30 km
  true                            1.077            4.655 / 4.836        4.658 / 4.834
  R only                          1 (fixed)        4.676 / 4.676        4.641 / 4.641
  h        1.86       1.43        0.999 [1.002]    4.760 / 4.759        4.657 / 4.655
  f1       1.52       1 (fixed)   0.999 [1.002]    4.787 / 4.785        4.659 / 4.658
  x03      1.59       1.37        1.018 [1.075]    4.739 / 4.782        4.660 / 4.685
  posterior-mean model Love - true: h -0.1..-0.5 %, f1 +0.1..-0.2 %, x03 -0.03..-0.3 % (5-7 s)
Reading: the short-period Love waves do raise Vsh right below the Moho (4.68 -> 4.76-4.79 km/s at 10 km), but
isotropically: Vsv rises with it (too fast, true 4.655) and xi stays at 1. The 20-150 s Rayleigh data hardly
constrain Vsv at 7-30 km, so an isotropic speed-up costs nothing there, while anisotropy costs prior: with the
hierarchical prior its strength collapses to the strongest value (sigma_xi = 0.005) in both h and f1. Only the
fixed, weaker prior (x03, 0.03) lets some xi in (1.018 at 10 km, 95 % up to 1.075; true 1.077). Getting xi right
needs Vsv pinned at those depths (e.g. short-period Rayleigh ambient noise) or a weaker xi prior.
