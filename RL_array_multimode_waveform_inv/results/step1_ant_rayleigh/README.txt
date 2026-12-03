Step 1 (D1_step1_Bayesian_disp.m) with Love and Rayleigh ambient-noise data, xi sampled (opt.s1b_love, opt.s1b_rayleigh_an)
Data (synthetic from PA5 = pa5_5km, noise added):
  Rayleigh branch 0, 24 periods 20-150 s, 0.25 % (array; seed 1)
  Love branch 0, 11 periods 5-7 s, even in frequency, 0.5 % (seed 1)                      [as step1_love11]
  NEW Rayleigh 1st overtone (MINEOS branch 1), 11 periods 5-10 s, even in frequency, 0.5 % (seed 2)
  NEW Rayleigh fundamental (branch 0), 8 periods 13-20 s, even in frequency, 0.5 % (seed 3)
  (In this ocean model the MINEOS branch 0 at 5-10 s is the slow seafloor mode, 1.6-2.0 km/s; branch 1, 3.55-4.21
  km/s with 40-80 % of its Vsv sensitivity at 7-60 km, is the ambient-noise first overtone.)
Each ambient-noise set has its own error multiplier. 4 chains, 10 000 iterations (5 000 burn-in), 2 re-linearizations.
Run script: queue_s1AN.sh (sets: s1an_common.m). Variants (as step1_love11):
  h   : xi prior toward 1 as in D3 (strength sampled on [0.005 0.2]); error multipliers sampled
  f1  : as h, Love and ambient-noise Rayleigh multipliers fixed at 1
  x03 : fixed xi prior strength 0.03; multipliers sampled

Reduced chi^2 of the posterior-mean model (MINEOS) [error multiplier]; start model: Love 3.4, 1st ov. 8.3, fund. AN 9.5
          Love          1st overtone   fund. 13-20 s   array 20-150 s   xi prior strength
  h       5.71 [2.47]   3.87 [1.92]    2.65 [1.79]     1.15             0.005 (collapsed)
  f1      4.33 [1]      3.41 [1]       2.43 [1]        1.22             0.005 (collapsed)
  x03     1.84 [1.40]   1.80 [1.41]    2.06 [1.56]     1.13             0.03 (fixed)

Posterior mean at 10 / 20 / 30 km below the seafloor (Moho at 7 km)
              xi                     Vsv                      Vsh
  true        1.079 1.078 1.077      4.655 4.656 4.658        4.836 4.835 4.834
  h           1.000 1.000 1.000      4.679 4.662 4.640        4.679 4.662 4.640
  f1          1.013 1.007 1.004      4.679 4.655 4.629        4.709 4.670 4.638
  x03         1.058 1.038 1.025      4.659 4.658 4.641        4.793 4.747 4.698
  x03 5-95 %  1.014-1.085 at 10 km, 1.012-1.057 at 20 km
  (Love only, step1_love11: h Vsv 4.760 at 10 km, xi 0.999; x03 Vsv 4.739, xi 1.018)

Reading: the ambient-noise Rayleigh data pin Vsv below the Moho (10 km: 4.66-4.68 km/s, true 4.655; it was
4.74-4.79 with Love only), so the Love data can no longer be fit by an isotropic speed-up. With the fixed prior
(x03) they are fit with xi instead: xi 1.058 at 10 km (true 1.077, inside the 5-95 % range), Vsh 4.79, all data
sets at chi^2 ~ 2. With the hierarchical xi prior (h, f1) the prior strength still collapses to its strongest value
(0.005) and xi stays ~1; the data then go unfit (Love chi^2 4-6; in h their errors are inflated, x2.5) rather than
paying the prior's cost. The hierarchical prior's normalization, -N log(sigma_xi) with N = (350-7)/10 = 34 terms,
is worth 34 ln 6 = 61 log units between sigma 0.03 and 0.005, more than the Love misfit it would remove (x03 vs h:
~20-30 units). For anisotropy in step 1, use a fixed xi prior strength (e.g. 0.03).
Next: line2g_x03 (D2 + D3 2g from the x03 step-1 model).
