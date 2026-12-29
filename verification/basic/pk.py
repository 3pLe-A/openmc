"""Exact point-kinetics reference solutions used by the verification scripts.

    dn/dt   = (rho - beta)/Lambda * n + sum_i lambda_i C_i
    dC_i/dt = beta_i/Lambda * n - lambda_i C_i

The solution of this linear system with constant coefficients is computed
exactly with the matrix exponential; step averages use the augmented-matrix
trick  int_0^t exp(A s) ds = [expm([[A, I], [0, 0]] t)]_{12}.
The inhour roots are also returned (eigenvalues of A).
"""
import numpy as np
from scipy.linalg import expm


def pk_matrix(rho, beta_i, lam_i, Lambda):
    beta_i = np.atleast_1d(np.asarray(beta_i, float))
    lam_i = np.atleast_1d(np.asarray(lam_i, float))
    G = len(beta_i)
    A = np.zeros((G + 1, G + 1))
    A[0, 0] = (rho - beta_i.sum()) / Lambda
    A[0, 1:] = lam_i
    A[1:, 0] = beta_i / Lambda
    A[1:, 1:] = -np.diag(lam_i)
    return A


def equilibrium(beta_i, lam_i, Lambda, n0=1.0):
    beta_i = np.atleast_1d(np.asarray(beta_i, float))
    lam_i = np.atleast_1d(np.asarray(lam_i, float))
    return np.concatenate([[n0], beta_i / (lam_i * Lambda) * n0])


def inhour_roots(rho, beta_i, lam_i, Lambda):
    return np.sort(np.linalg.eigvals(pk_matrix(rho, beta_i, lam_i, Lambda)).real)


def solve(times, rho_of_step, beta_i, lam_i, Lambda, y0=None):
    """Exact solution for piecewise-constant reactivity.

    Parameters
    ----------
    times : array (N+1,)
        Census times t_0..t_N
    rho_of_step : callable(step) -> reactivity during [t_step, t_step+1]
    Returns
    -------
    y_end : (N, G+1) state at t_1..t_N
    y_avg : (N, G+1) step-averaged state
    """
    if y0 is None:
        y0 = equilibrium(beta_i, lam_i, Lambda)
    y = np.array(y0, float)
    n = len(y)
    y_end, y_avg = [], []
    for s in range(len(times) - 1):
        dt = times[s + 1] - times[s]
        A = pk_matrix(rho_of_step(s), beta_i, lam_i, Lambda)
        M = np.zeros((2 * n, 2 * n))
        M[:n, :n] = A * dt
        M[:n, n:] = np.eye(n) * dt
        E = expm(M)
        y_new = E[:n, :n] @ y
        avg = (E[:n, n:] @ y) / dt
        y_end.append(y_new)
        y_avg.append(avg)
        y = y_new
    return np.array(y_end), np.array(y_avg)


# Keepin 6-group thermal U-235 data
BETA6 = np.array([0.000215, 0.001424, 0.001274, 0.002568, 0.000748, 0.000273])
LAM6 = np.array([0.0124, 0.0305, 0.111, 0.301, 1.14, 3.01])
BETA1 = np.array([BETA6.sum()])
# one-group decay constant giving the same mean precursor lifetime-weighted
# reactivity response: 1/lambda = sum(beta_i/lambda_i)/beta
LAM1 = np.array([BETA6.sum() / (BETA6 / LAM6).sum()])
