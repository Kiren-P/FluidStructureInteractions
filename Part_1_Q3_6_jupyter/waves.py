"""
waves.py: wave functions for the FSI group assignment (Part I Q3, Q4; reused in Parts II, III).

Import in a notebook in the same folder with:
    from waves import g, pierson_moskowitz, jonswap, wavenumber, moments,
                      random_phase_series, stokes2_narrowband, zero_upcrossings

Notation follows lectures 3 and 5 (see Lectures/lecture-summaries.md):
  E(f)  variance density spectrum [m2/Hz]
  m_n   spectral moments, m_n = integral f^n E(f) df
  k     wavenumber [rad/m], from the dispersion relation omega^2 = g k tanh(k h)
"""
import numpy as np

g = 9.81  # gravitational acceleration [m/s2]


def pierson_moskowitz(f, Hs, Tp):
    """Pierson-Moskowitz variance density E_PM(f) [m2/Hz], fully developed sea (L5 slide 12/17).

        E_PM(f) = 5/16 Hs^2 fp^4 f^-5 exp(-5/4 (fp/f)^4)
    """
    f = np.asarray(f, dtype=float)
    fp = 1.0 / Tp
    f_safe = np.where(f > 0, f, np.inf)              # E(0) = 0, avoids division by 0
    return 5 / 16 * Hs**2 * fp**4 * f_safe**-5 * np.exp(-1.25 * (fp / f_safe)**4)


def jonswap(f, Hs, Tp, gamma=3.3):
    """JONSWAP variance density E(f) [m2/Hz], lecture-5 form (Hasselmann et al. 1973).

        E(f)    = A_gamma * E_PM(f) * gamma^exp(-(f - fp)^2 / (2 sigma^2 fp^2))
        E_PM(f) = 5/16 Hs^2 fp^4 f^-5 exp(-5/4 (fp/f)^4)       (Pierson-Moskowitz)
        A_gamma = 1 - 0.287 ln(gamma)                           (keeps m0 ~ Hs^2/16)
        sigma   = 0.07 for f <= fp, 0.09 for f > fp

    f: frequencies [Hz] (array), Hs: significant wave height H_m0 [m],
    Tp: peak period [s], gamma: peak enhancement factor [-].
    """
    f = np.asarray(f, dtype=float)
    fp = 1.0 / Tp
    sigma = np.where(f <= fp, 0.07, 0.09)
    E_pm = pierson_moskowitz(f, Hs, Tp)
    A_gamma = 1 - 0.287 * np.log(gamma)
    return A_gamma * E_pm * gamma ** np.exp(-((f - fp)**2) / (2 * sigma**2 * fp**2))


def wavenumber(T, h):
    """Wavenumber k [rad/m] from omega^2 = g k tanh(k h), Newton-Raphson (L3 appendix).

    Start from the deep-water value k0 = omega^2 / g. Works for scalars and arrays of T.
    """
    w = 2 * np.pi / np.asarray(T, dtype=float)
    k = w**2 / g
    for _ in range(50):
        F = g * k * np.tanh(k * h) - w**2
        dF = g * np.tanh(k * h) + g * k * h / np.cosh(k * h)**2
        k = k - F / dF
    return k


def moments(f, E, orders=(-1, 0, 1, 2)):
    """Spectral moments m_n = integral f^n E(f) df, as a dict {n: m_n}.

    Rectangle rule as in L5 slide 9/17:  m_n ~ sum_k f_k^n E(f_k) df,
    every point at full weight. f must be a uniform grid with step df.
    The point f = 0 is left out, because f^-1 is infinite there (and E(0) = 0 anyway).
    """
    f, E = np.asarray(f, dtype=float), np.asarray(E, dtype=float)
    df = f[1] - f[0]                       # uniform frequency step [Hz]
    pos = f > 0
    return {n: np.sum(f[pos]**n * E[pos]) * df for n in orders}


# ---------------------------------------------------------------------- Q4: time series
def random_phase_series(t, f, E, h, z=0.0, seed=1):
    """Linear random-phase time series of eta(t) and u(z,t) at x = 0 (L5 slide 5/17, L3 slide 16/27).

        eta(t)   = sum_i a_i cos(2 pi f_i t + alpha_i),      a_i = sqrt(2 E(f_i) df)
        u(z, t)  = sum_i a_i w_i cosh k_i(z+h)/sinh k_i h cos(2 pi f_i t + alpha_i)

    t: time axis [s]; f: uniform frequency axis [Hz] with step df (no f = 0);
    E: spectrum at f [m2/Hz]; h: depth [m]; z: level (0 = still water level) [m];
    seed: seed of the random phases alpha_i ~ U[0, 2 pi), so a run can be repeated.
    Returns eta, u, and a dict with the components (a, alpha, k).
    """
    f, E, t = (np.asarray(v, dtype=float) for v in (f, E, t))
    df = f[1] - f[0]
    a = np.sqrt(2 * E * df)                         # amplitude per component [m]
    alpha = np.random.default_rng(seed).uniform(0, 2 * np.pi, f.size)   # random phases
    w = 2 * np.pi * f
    k = wavenumber(1 / f, h)                         # each component obeys the dispersion relation
    Hu = w * np.cosh(k * (z + h)) / np.sinh(k * h)   # velocity transfer function (L5 slide 15/17)
    eta, u = np.zeros_like(t), np.zeros_like(t)
    for ai, wi, ali, Hui in zip(a, w, alpha, Hu):   # add the components one by one (saves memory)
        c = np.cos(wi * t + ali)
        eta += ai * c
        u += ai * Hui * c
    return eta, u, {"a": a, "alpha": alpha, "k": k}


def stokes2_narrowband(eta1, Tp, h, z=0.0):
    """Second-order super-harmonics with the narrowband method of L6 slide 17/25.

    1. analytic signal (Hilbert transform): eta1 + i H[eta1] = A(t) exp(i theta(t))
    2. carrier at the peak: w_p = 2 pi / Tp, k_p from the dispersion relation
    3. Stokes 2nd order with a -> A(t), phase -> theta(t)  (L6 slide 6/25):
         eta22 = G(k_p h) k_p A^2 cos(2 theta),   G(kh) = cosh kh (2 + cosh 2kh) / (4 sinh^3 kh)
         u22   = 3/4 A^2 w_p k_p cosh 2k_p(z+h) / sinh^4(k_p h) cos(2 theta)   (from phi_2)
    Returns eta22, u22, A (envelope) and theta (phase).
    """
    from scipy.signal import hilbert
    zeta = hilbert(eta1)                             # analytic signal
    A, theta = np.abs(zeta), np.angle(zeta)          # envelope and phase
    wp = 2 * np.pi / Tp
    kp = wavenumber(Tp, h)
    G = np.cosh(kp * h) * (2 + np.cosh(2 * kp * h)) / (4 * np.sinh(kp * h)**3)
    eta22 = G * kp * A**2 * np.cos(2 * theta)
    u22 = 0.75 * A**2 * wp * kp * np.cosh(2 * kp * (z + h)) / np.sinh(kp * h)**4 * np.cos(2 * theta)
    return eta22, u22, A, theta


def zero_upcrossings(x, t):
    """Zero up-crossing analysis (L5 slide 6/17): one wave = record between two successive up-crossings.

    Returns per wave: height H (max - min), period T (time between two up-crossings) and crest elevation (max).
    """
    iu = np.where((x[:-1] < 0) & (x[1:] >= 0))[0]      # samples where x goes from below to above zero
    waves = list(zip(iu[:-1], iu[1:]))                  # start and end sample of each wave
    H = np.array([x[a:b].max() - x[a:b].min() for a, b in waves])
    T = np.diff(t[iu])
    crest = np.array([x[a:b].max() for a, b in waves])
    return H, T, crest
