Love Vsh kernels of the true model (pa5_5km; 5 km water) at ambient-noise periods (5-8 s) vs the
teleseismic band (10-48 s), branches 0 and 1 (MINEOS toroidal modes to 210 mHz; mineos_modes.m).
plot_short_kern.m draws love_kernels_short.png and prints kernel_fractions.txt: the fraction of the
relative Vsh kernel (dc/c)/(dVsh/Vsh) in depth bins below the seafloor (crust = 0-7 km; the step-2
inversion starts at the Moho, 7 km, with the crust fixed).
- Branch 0 at 5-8 s is the crust/lid-guided wave: 89/80/69/59 % of its Vsh sensitivity in the crust at
  5/6/7/8 s, 11/20/30/39 % in 7-30 km, essentially nothing below 30 km.
- Branches 0 and 1 swap character between 8 and 10 s (c 4.43 vs 4.50 km/s at 8 s): at >= 10 s branch 0 is
  the LVZ-trapped wave (centroid ~150-160 km) and the crust/lid wave continues as branch 1 (10 s: 41 %
  crust, 48 % 7-30 km; 16 s: 9 % crust, 21 % 7-30 km, the rest spread to > 200 km). So the ambient-noise
  "fundamental" at 5-7 s is the same physical wave as the teleseismic branch 1 at 16-20 s.
