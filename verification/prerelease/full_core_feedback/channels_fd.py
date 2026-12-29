"""Many independent fuel channels: radial conduction, finite volumes (reference
for the COMSOL model). Same scheme as feedback/thermal_fd.py, vectorised over
channels. BEAVRS pin; constant properties; no conduction between channels."""
import numpy as np
from scipy.linalg import solve_banded
R_F, R_CI, R_CO = 0.39218e-2, 0.40005e-2, 0.45720e-2     # BEAVRS pin [m]
K_F, RHO_F, CP_F = 3.0, 10300.0, 300.0
H_GAP = 1.0e4; K_G = H_GAP * R_F * np.log(R_CI / R_F)
K_C, RHO_C, CP_C = 16.0, 6550.0, 330.0
H_COOL, T_COOL = 3.0e4, 566.483


class Channels:
    def __init__(self, nf=40, ng=2, nc=8):
        e = np.concatenate([np.linspace(0, R_F, nf + 1), np.linspace(R_F, R_CI, ng + 1)[1:], np.linspace(R_CI, R_CO, nc + 1)[1:]])
        self.rc = rc = .5 * (e[1:] + e[:-1]); n = self.n = len(rc)
        dom = np.array([0] * nf + [1] * ng + [2] * nc)
        k = np.choose(dom, [K_F, K_G, K_C]); self.vol = np.pi * (e[1:]**2 - e[:-1]**2)
        self.C = np.choose(dom, [RHO_F * CP_F, 1.0, RHO_C * CP_C]) * self.vol
        self.fuel = dom == 0; self.vf = self.vol[self.fuel].sum()
        G = np.zeros(n + 1)
        G[1:n] = 1 / (np.log(e[1:n] / rc[:-1]) / (2 * np.pi * k[:-1]) + np.log(rc[1:] / e[1:n]) / (2 * np.pi * k[1:]))
        G[n] = 1 / (np.log(R_CO / rc[-1]) / (2 * np.pi * k[-1]) + 1 / (2 * np.pi * R_CO * H_COOL))
        self.G = G; ab = np.zeros((3, n)); ab[1] = G[:-1] + G[1:]; ab[0, 1:] = -G[1:-1]; ab[2, :-1] = -G[1:-1]; self.ab = ab

    def _src(self, q):
        q = np.atleast_1d(np.asarray(q, float)); s = np.zeros((self.n, len(q)))
        s[self.fuel] = np.outer(self.vol[self.fuel] / self.vf, q); s[-1] += self.G[-1] * T_COOL
        return s

    def reset(self, q):
        self.T = solve_banded((1, 1), self.ab, self._src(q))

    def advance(self, dt, q, nsub=20):
        lhs = self.ab.copy(); h = dt / nsub; lhs[1] += self.C / h; s = self._src(q)
        for _ in range(nsub):
            self.T = solve_banded((1, 1), lhs, (self.C / h)[:, None] * self.T + s)

    def fuel_avg(self):
        return self.vol[self.fuel] @ self.T[self.fuel] / self.vf

    def heat(self):
        """stored heat [J/m] above T_COOL and heat flow to the coolant [W/m]"""
        return self.C @ (self.T - T_COOL), self.G[-1] * (self.T[-1] - T_COOL)


def analytic_fuel_avg(q):
    q = np.asarray(q, float)
    return (T_COOL + q / (2 * np.pi * R_CO * H_COOL) + q * np.log(R_CO / R_CI) / (2 * np.pi * K_C)
            + q / (2 * np.pi * R_F * H_GAP) + q / (8 * np.pi * K_F))
