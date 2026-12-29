"""Fission-matrix kinetics by region, from static OpenMC tallies only.
y_j  = neutrons in flight born in region j (exponential lifetime l_j)
c_gi = precursors of group g in region i (expected delayed neutrons)
 dy/dt = -y/l + Fp (y/l)/kd + sum_g lam_g c_g ;  dc_g/dt = b_g Fd (y/l)/kd - lam_g c_g
F(i<-j) = tally(j,i)/source(j); source(j) = share of nu-fission production in j (eigenvalue balance)."""
import glob, os, sys
import numpy as np, scipy.linalg as sl
H = os.path.dirname(os.path.abspath(__file__)); OLD = os.path.expandvars('$OPENMC_TD_ROOT/prerelease/full_core_feedback')
class FM:
    def __init__(s, files, beta_i, lam_i, k_target=None, Lam=None):
        s._lu = {}                                  # per instance (a class-level cache mixed up seeds)
        z = [np.load(f) for f in files]; av = lambda k: np.mean([x[k] for x in z], 0); s.fu = fu = z[0]['fuelled']; ix = np.ix_(fu, fu)
        nu, nud, fis = (av(k)[ix].T for k in ('nu', 'nud', 'fis')); src = nu.sum(1) / nu.sum()          # [i, j]
        s.src, s.l = src, av('life')[fu] / src; Fd = nud / src; Fp = (nu - nud) / src; s.Ff = fis / src
        s.k, s.phi = s.eig(Fp + Fd); s.kl, s.adj = s.eig((Fp + Fd).T)
        b = (s.adj @ (Fd @ s.phi)) / (s.adj @ ((Fp + Fd) @ s.phi)); s.beta_fm = b; x = beta_i.sum() / b     # delayed emission scaled to the IFP beta_eff
        r = 1 if k_target is None else k_target / s.k; tot = Fp + Fd; s.Fd = Fd * x * r; s.Fp = tot * r - s.Fd; s.Ff = s.Ff * r
        if Lam: s.l = s.l * Lam * (k_target or s.k) * (s.adj @ s.phi) / (s.adj @ (s.l * s.phi))     # time to next fission, not to removal: scaled to the IFP Lambda
        s.lam = lam_i; s.b = beta_i / beta_i.sum()
    @staticmethod
    def eig(A, n=3000):
        v = np.ones(len(A)) / len(A)
        for _ in range(n):
            w = A @ v; k = w.sum() / v.sum(); w /= w.sum()
            if abs(w - v).sum() < 1e-11: break
            v = w
        return k, w
    def run(s, t, kd, fis0, sub=40, y0=None):
        """fis0: initial fission-source shape by region (sum 1). Precursors in equilibrium with it at total production kd."""
        n = len(fis0); beta = s.beta(s); P0 = 1.0                                   # total nu-fission production / kd = 1 per s
        c = [bg * beta / lg * fis0 for bg, lg in zip(s.b, s.lam)]; y = s.l * fis0 if y0 is None else y0
        out = []
        for a, b in zip(t[:-1], t[1:]):
            # graded implicit substeps, Crank-Nicolson after two backward-Euler steps
            h = (b - a) / sub; f = 0
            if (h, kd) not in s._lu:
                A = np.diag(1 / s.l) - (s.Fp / s.l) / kd; D = (s.Fd / s.l) / kd
                G = sum(lg * bg * h / (1 + lg * h) for lg, bg in zip(s.lam, s.b)); s._lu[h, kd] = sl.lu_factor(np.eye(n) + h * (A - G * D)), D
            lu, D = s._lu[h, kd]
            for _ in range(sub):
                y = sl.lu_solve(lu, y + h * sum(lg / (1 + lg * h) * cg for lg, cg in zip(s.lam, c))); d = D @ y
                c = [(cg + h * bg * d) / (1 + lg * h) for cg, bg, lg in zip(c, s.b, s.lam)]; f = f + s.Ff @ (y / s.l) / sub
            out.append(f)
        return np.array(out)
    @staticmethod
    def beta(s): return (s.Fd.sum(0) @ s.phi) / ((s.Fd + s.Fp).sum(0) @ s.phi)
