"""Point kinetics coupled to the radial pin model of thermal_fd.

    rho(t) = rho_ext + alpha_D * (Tf(t) - Tf0)      (dynamic-mode reactivity)
    P(t)   = P0 * n(t)/n(0)

Two variants:
* continuous: operator splitting with small sub-steps h (converged in h);
  this is the reference.
* lagged: reproduces the explicit coupling of the Monte Carlo driver
  exactly - over each census interval [t_k, t_k+1] the reactivity uses the
  fuel temperature at t_k, and the thermal model is advanced with the
  step-averaged power of that interval. Comparing both gives the error of the
  explicit coupling for a given census grid.
"""
import numpy as np
from scipy.linalg import expm

import thermal_fd as th


def _A(rho, beta_i, lam_i, Lam):
    G = len(beta_i)
    A = np.zeros((G + 1, G + 1))
    A[0, 0] = (rho - np.sum(beta_i)) / Lam
    A[0, 1:] = lam_i
    A[1:, 0] = np.asarray(beta_i) / Lam
    A[1:, 1:] = -np.diag(lam_i)
    return A


def _step(y, rho, dt, beta_i, lam_i, Lam):
    """Exact PK step with constant rho; returns end state and step average."""
    n = len(y)
    M = np.zeros((2 * n, 2 * n))
    M[:n, :n] = _A(rho, beta_i, lam_i, Lam) * dt
    M[:n, n:] = np.eye(n) * dt
    E = expm(M)
    return E[:n, :n] @ y, (E[:n, n:] @ y) / dt


def equilibrium(beta_i, lam_i, Lam):
    return np.concatenate([[1.0], np.asarray(beta_i) / (np.asarray(lam_i) * Lam)])


def run(times, rho_ext, alpha, beta_i, lam_i, Lam, q0, lagged=False,
        h=2.0e-5, rhocp_scale=1.0, feedback=True, pin=None):
    """Returns dict with step-averaged n, step-start/-end fuel temperature.

    times: census times; rho_ext: callable(t) or float (applied for t >= 0+)
    q0: initial linear power [W/m]."""
    beta_i = np.asarray(beta_i, float)
    lam_i = np.asarray(lam_i, float)
    rext = rho_ext if callable(rho_ext) else (lambda t, r=rho_ext: r)
    p = pin or th.Pin(rhocp_scale=rhocp_scale)
    p.steady(q0)
    T0 = p.fuel_avg()
    y = equilibrium(beta_i, lam_i, Lam)
    n_avg, T_start, T_end = [], [], []
    for k in range(len(times) - 1):
        t0, t1 = times[k], times[k + 1]
        T_start.append(p.fuel_avg())
        if lagged:
            rho = rext(t0) + (alpha * (p.fuel_avg() - T0) if feedback else 0.0)
            y, avg = _step(y, rho, t1 - t0, beta_i, lam_i, Lam)
            p.advance(t1 - t0, q0 * avg[0], nsub=max(4, int((t1 - t0) / h)))
            n_avg.append(avg[0])
        else:
            m = max(1, int(np.ceil((t1 - t0) / h)))
            hh = (t1 - t0) / m
            acc = 0.0
            for j in range(m):
                tj = t0 + j * hh
                # midpoint-type splitting: half thermal, PK, half thermal
                rho = rext(tj) + (alpha * (p.fuel_avg() - T0) if feedback else 0.0)
                y, avg = _step(y, rho, hh, beta_i, lam_i, Lam)
                p.advance(hh, q0 * avg[0], nsub=1)
                acc += avg[0] * hh
            n_avg.append(acc / (t1 - t0))
        T_end.append(p.fuel_avg())
    return {'n_avg': np.array(n_avg), 'T_start': np.array(T_start),
            'T_end': np.array(T_end), 'T0': T0}
