"""Thermal program behind the exchange protocol (separate process).

usage: python thermal_server.py <exchange_dir> fd|comsol [options]

fd:     the finite-volume reference model (thermal_fd.Pin)
comsol: COMSOL Multiphysics through MPh (comsol_backend.py)
"""
import sys

import exchange


class FDBackend:
    def __init__(self, nsub_per_step=20):
        import thermal_fd as th
        self.th = th
        self.nsub = nsub_per_step
        self.pin = None

    def reset(self, q_lin, scale):
        self.pin = self.th.Pin(rhocp_scale=scale)
        self.pin.steady(q_lin)

    def advance(self, dt, q_lin):
        self.pin.advance(dt, q_lin, nsub=self.nsub)

    def fuel_avg(self):
        return self.pin.fuel_avg()

    def profile(self):
        return self.pin.rc, self.pin.T


if __name__ == '__main__':
    d, kind = sys.argv[1], sys.argv[2]
    if kind == 'fd':
        backend = FDBackend()
    else:
        from comsol_backend import ComsolBackend
        backend = ComsolBackend(*sys.argv[3:])
    try:
        exchange.serve(d, backend)
    finally:
        if hasattr(backend, 'close'):
            backend.close()
