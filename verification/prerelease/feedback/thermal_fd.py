"""Transient radial heat conduction in a PWR fuel pin (independent reference).

Domains: UO2 pellet [0, R_F], gap [R_F, R_CI] (conductive layer with the
conductivity that gives the gap conductance H_GAP, negligible heat
capacity), Zircaloy clad [R_CI, R_CO]; convective film H_COOL to T_COOL at
R_CO. Constant properties, uniform volumetric heat source in the pellet.

Finite volumes in r (cell-centred, conservative fluxes, harmonic interface
conductivities), implicit Euler or Crank-Nicolson in time. The same
geometry and data are used for the COMSOL model, so this module serves as
(1) the analytic steady solution, (2) the thermal half of the
point-kinetics reference, (3) a stand-in backend for the exchange protocol.
"""
import numpy as np
from scipy.linalg import solve_banded

# geometry [m]
R_F, R_CI, R_CO = 0.4096e-2, 0.4180e-2, 0.4750e-2
H_PIN = 0.20  # active height of the OpenMC pin cell [m] (20 cm)
# data
K_F, RHO_F, CP_F = 3.0, 10300.0, 300.0     # UO2
H_GAP = 1.0e4                               # gap conductance [W/m2K]
K_G = H_GAP * R_F * np.log(R_CI / R_F)      # equivalent gap conductivity
RHO_G, CP_G = 1.0, 1.0                      # negligible heat capacity
K_C, RHO_C, CP_C = 16.0, 6550.0, 330.0      # Zircaloy
H_COOL, T_COOL = 3.0e4, 565.0               # film coefficient, bulk T


class Pin:
    def __init__(self, nf=40, ng=2, nc=8, rhocp_scale=1.0):
        """rhocp_scale multiplies the fuel heat capacity (used to shorten the
        thermal time scale of the feedback test; stated where used)."""
        edges = np.concatenate([np.linspace(0, R_F, nf + 1),
                                np.linspace(R_F, R_CI, ng + 1)[1:],
                                np.linspace(R_CI, R_CO, nc + 1)[1:]])
        self.edges = edges
        self.rc = 0.5 * (edges[1:] + edges[:-1])
        n = len(self.rc)
        dom = np.array([0] * nf + [1] * ng + [2] * nc)
        self.dom = dom
        self.k = np.choose(dom, [K_F, K_G, K_C])
        self.rhocp = np.choose(dom, [RHO_F * CP_F * rhocp_scale,
                                     RHO_G * CP_G, RHO_C * CP_C])
        self.vol = np.pi * (edges[1:]**2 - edges[:-1]**2)   # per unit length
        self.fuel = dom == 0
        self.vfuel = self.vol[self.fuel].sum()
        # conductances between neighbouring cells (per unit length)
        G = np.zeros(n + 1)
        for i in range(1, n):
            ri, ro = self.rc[i - 1], self.rc[i]
            re = edges[i]
            # series resistance of two half cells in cylindrical geometry
            res = (np.log(re / ri) / (2 * np.pi * self.k[i - 1]) +
                   np.log(ro / re) / (2 * np.pi * self.k[i]))
            G[i] = 1.0 / res
        # outer boundary: half cell + film
        res = (np.log(R_CO / self.rc[-1]) / (2 * np.pi * self.k[-1]) +
               1.0 / (2 * np.pi * R_CO * H_COOL))
        G[n] = 1.0 / res
        self.G = G
        self.n = n
        self.T = np.full(n, T_COOL)

    # q_lin: linear power [W/m]; heat source uniform in the pellet
    def source(self, q_lin):
        s = np.zeros(self.n)
        s[self.fuel] = q_lin * self.vol[self.fuel] / self.vfuel
        return s

    def _matrix(self):
        """Banded conductance matrix A with A T = heat flow out of cells."""
        n, G = self.n, self.G
        ab = np.zeros((3, n))
        diag = G[:-1] + G[1:]
        ab[1] = diag
        ab[0, 1:] = -G[1:-1]
        ab[2, :-1] = -G[1:-1]
        return ab

    def steady(self, q_lin):
        ab = self._matrix()
        b = self.source(q_lin)
        b[-1] += self.G[-1] * T_COOL
        self.T = solve_banded((1, 1), ab, b)
        return self.T

    def advance(self, dt, q_lin, nsub=20, theta=1.0):
        """Advance by dt with constant linear power (theta=1: implicit Euler,
        0.5: Crank-Nicolson)."""
        ab = self._matrix()
        C = self.rhocp * self.vol
        h = dt / nsub
        s = self.source(q_lin)
        s[-1] += self.G[-1] * T_COOL
        lhs = ab * theta
        lhs[1] += C / h
        for _ in range(nsub):
            # explicit part: (A T)_i = diag_i T_i - G_i T_{i-1} - G_{i+1} T_{i+1}
            ATf = ab[1] * self.T
            ATf[1:] -= self.G[1:-1] * self.T[:-1]
            ATf[:-1] -= self.G[1:-1] * self.T[1:]
            rhs = C / h * self.T + s - (1 - theta) * ATf
            self.T = solve_banded((1, 1), lhs, rhs)
        return self.T

    def fuel_avg(self):
        return float(np.sum(self.T[self.fuel] * self.vol[self.fuel]) / self.vfuel)


def analytic_steady(r, q_lin):
    """Exact steady temperature for constant properties."""
    q3 = q_lin / (np.pi * R_F**2)
    T_co = T_COOL + q_lin / (2 * np.pi * R_CO * H_COOL)
    T_ci = T_co + q_lin * np.log(R_CO / R_CI) / (2 * np.pi * K_C)
    T_fs = T_ci + q_lin / (2 * np.pi * R_F * H_GAP)
    r = np.asarray(r, float)
    T = np.where(r <= R_F, T_fs + q3 * (R_F**2 - r**2) / (4 * K_F),
         np.where(r <= R_CI, T_fs - (T_fs - T_ci) * np.log(r / R_F) / np.log(R_CI / R_F),
                  T_ci - (T_ci - T_co) * np.log(r / R_CI) / np.log(R_CO / R_CI)))
    return T


def analytic_fuel_avg(q_lin):
    q3 = q_lin / (np.pi * R_F**2)
    return float(analytic_steady([R_F], q_lin)[0] + q3 * R_F**2 / (8 * K_F))
