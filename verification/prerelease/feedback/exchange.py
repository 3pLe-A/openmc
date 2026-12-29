"""File-based exchange between the OpenMC driver and an external thermal
program running as a separate process.

Protocol (one directory, sequence-numbered JSON messages):
  client writes  req_<session>_<seq>.json   {"cmd": ..., ...}
  server writes  rep_<session>_<seq>.json   {"ok": true, ...}
Both sides write to a temporary name and rename it, so a reader never sees a
partial file (rename is atomic on POSIX). Commands:
  reset   {q_lin, rhocp_scale}   -> steady state at q_lin; returns Tf_avg
  advance {t0, t1, q_lin}        -> advance the stored state over [t0, t1]
                                    with constant linear power; returns
                                    Tf_avg at t1 and solver wall time
  profile {}                     -> r [m], T [K] of the current state
  quit    {}
Units: SI (W/m, K, s, m). The protocol carries only scalars, so any solver
(COMSOL, an FE code, the FD reference) can sit behind it.
"""
import json
import os
import time


def _write(path, obj):
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(obj, f)
    os.replace(tmp, path)


def _wait(path, timeout, poll=2e-4):
    t = time.time()
    while not os.path.exists(path):
        if time.time() - t > timeout:
            raise TimeoutError(f'no message {path} after {timeout} s')
        time.sleep(poll)
    with open(path) as f:
        obj = json.load(f)
    os.remove(path)
    return obj


class Client:
    """One client session. File names carry a session id, so several
    sessions (e.g. a verification run, then a transient) can talk to the
    same long-running server one after another."""

    def __init__(self, directory, timeout=600.0):
        import uuid
        self.dir = directory
        self.sid = uuid.uuid4().hex[:8]
        self.seq = 0
        self.timeout = timeout
        os.makedirs(directory, exist_ok=True)

    def request(self, cmd, **kw):
        self.seq += 1
        tag = f'{self.sid}_{self.seq:07d}'
        t = time.time()
        _write(os.path.join(self.dir, f'req_{tag}.json'), dict(cmd=cmd, **kw))
        rep = _wait(os.path.join(self.dir, f'rep_{tag}.json'), self.timeout)
        rep['roundtrip_s'] = time.time() - t
        if not rep.get('ok', False):
            raise RuntimeError(f'thermal server error: {rep}')
        return rep


def serve(directory, backend, timeout=36000.0, poll=2e-4):
    """Serve requests (oldest first) until 'quit'. backend: object with
    reset(q, scale), advance(dt, q), fuel_avg(), profile()."""
    import glob
    t_idle = time.time()
    while True:
        reqs = sorted(glob.glob(os.path.join(directory, 'req_*.json')),
                      key=os.path.getmtime)
        if not reqs:
            if time.time() - t_idle > timeout:
                raise TimeoutError('no request')
            time.sleep(poll)
            continue
        path = reqs[0]
        tag = os.path.basename(path)[4:-5]
        with open(path) as f:
            req = json.load(f)
        os.remove(path)
        rep = {'ok': True}
        t = time.time()
        try:
            cmd = req['cmd']
            if cmd == 'reset':
                backend.reset(req['q_lin'], req.get('rhocp_scale', 1.0))
            elif cmd == 'advance':
                backend.advance(req['t1'] - req['t0'], req['q_lin'])
            elif cmd == 'profile':
                r, T = backend.profile()
                rep.update(r=list(map(float, r)), T=list(map(float, T)))
            elif cmd == 'quit':
                _write(os.path.join(directory, f'rep_{tag}.json'), rep)
                return
            rep['Tf_avg'] = float(backend.fuel_avg())
        except Exception as e:  # report, keep serving
            rep = {'ok': False, 'error': repr(e)}
        rep['solver_wall_s'] = time.time() - t
        _write(os.path.join(directory, f'rep_{tag}.json'), rep)
        t_idle = time.time()
