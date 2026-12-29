"""Point kinetics coupled to the same regional pin model (reference for the
full-core cases). Reactivity = rod worth (static, precise) + Doppler:
  rho_D = a1 * <sqrt(T) - sqrt(T0)>_w,  w ~ (regional power)^2 / pins   (first-order
perturbation weight; `flat` uses w ~ power). a1 from static runs with a uniform
temperature rise. The power SHAPE is that of the static state after withdrawal,
constant in time: no delayed shape change, which is a known limit of this reference."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.expandvars('$OPENMC_TD_ROOT/basic'))
import pk, channels_fd as cf

def run(times, rho_rod, a1, beta_i, lam_i, Lam, q0, shape1, npins, T0, mode, amp=1.0, sub=20, lagged=False):
    """returns step-averaged fission rate relative to initial, reactivity, T end"""
    C = cf.Channels(nf=20, ng=1, nc=4); C.reset(q0); Ts = C.fuel_avg()
    p1 = shape1 / shape1.sum(); q1 = p1 * (q0 * npins).sum() / npins
    w = p1**2 / npins; w /= w.sum(); wm = q0 * npins / (q0 * npins).sum()
    y = pk.equilibrium(beta_i, lam_i, Lam); F, R, TT = [], [], []
    def rho():
        d = C.fuel_avg() - Ts
        if mode == 'off': return rho_rod
        T = T0 + (d if mode == 'space' else (d * wm).sum())
        return rho_rod + a1 * (w * (np.sqrt(T) - np.sqrt(T0))).sum()
    for a, b in zip(times[:-1], times[1:]):
        n = 1 if lagged else sub; h = (b - a) / n; f = 0
        for _ in range(n):
            r = rho(); e, av = pk.solve([0, h], lambda s: r, beta_i, lam_i, Lam, y); y = e[0]
            f += av[0, 0] / n; C.advance(h, q1 * av[0, 0] * amp, nsub=10 if lagged else 1)
        F.append(f); R.append(rho()); TT.append(C.fuel_avg())
    return np.array(F) * amp, np.array(R), np.array(TT)
