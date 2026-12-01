# Q3–Q6 code (FSI group assignment, group 5)

Part I Q3 (spectrum), Q4 (random-phase time series), Q5 (crests and heights vs Rayleigh) and Q6 (kinematics).

## Files
- `Q3_Q6.ipynb`: the notebook. Run all cells from top to bottom (about 1 minute). All choices are in the settings cell at the top.
- `waves.py`: functions used by the notebook (keep it in the same folder):
  - `jonswap`, `pierson_moskowitz`: spectra (L5 slide 12/17)
  - `moments`: spectral moments, rectangle rule (L5 slide 9/17)
  - `wavenumber`: dispersion relation ω² = gk tanh kh, Newton–Raphson (L3)
  - `random_phase_series`: linear η(t) and u(z,t) from the spectrum (L5 slide 5/17, L3 slide 16/27)
  - `stokes2_narrowband`: second-order super-harmonics, narrow-band method with the Hilbert envelope (L6 slide 17/25)
  - `zero_upcrossings`: wave heights, periods and crests per wave (L5 slide 6/17)
- Figures (made by the notebook): `Q3_spectrum.png` (report Figure 4), `Q4_verification.png` (Figure 5), `Q4b_second_order.png` (Figure 6), `Q5_rayleigh.png`, `Q6_kinematics.png`.

## Choices (same as in the report)
H_s = 6 m, h = 20 m, JONSWAP with γ = 3.3, T_p = 9 s (from ka = 0.15); record 3 h (Δf = 1/T_rec), band 0.04–0.50 Hz (N = 4968), Δt = 0.1 s, random phases with seed 1, x = 0, no current.

## Needed
Python with numpy, scipy and matplotlib (the TU Delft conda environment has all of them).
