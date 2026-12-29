"""File exchange with a separate thermal program: arrays as .npy, sequence-numbered,
written under a temporary name and renamed (a reader never sees a partial file)."""
import os, time, uuid
import numpy as np


def _save(path, a):
    t = path + '.tmp'
    with open(t, 'wb') as f: np.save(f, a)
    os.replace(t, path)


def _load(path, timeout):
    t = time.time()
    while not os.path.exists(path):
        if time.time() - t > timeout: raise TimeoutError(path)
        time.sleep(1e-3)
    a = np.load(path, allow_pickle=False); os.remove(path); return a


class Client:
    """same calls as channels_fd.Channels: reset(q), advance(dt, q), fuel_avg()"""
    def __init__(self, d, timeout=900.0):
        self.d, self.n, self.timeout = d, 0, timeout; self.sid = uuid.uuid4().hex[:8]; os.makedirs(d, exist_ok=True)

    def _ask(self, dt, q):
        self.n += 1; tag = f'{self.sid}_{self.n:07d}'
        _save(f'{self.d}/req_{tag}.npy', np.concatenate([[dt], q])); a = _load(f'{self.d}/rep_{tag}.npy', self.timeout)
        if not np.isfinite(a).all(): raise RuntimeError('thermal server error (see its log)')
        self.T = a

    def reset(self, q): self._ask(-1.0, q)
    def advance(self, dt, q): self._ask(dt, q)
    def fuel_avg(self): return self.T
    def quit(self): _save(f'{self.d}/req_{self.sid}_9999999.npy', np.array([-2.0]))


def serve(d, model, idle=7200.0):
    import glob, traceback
    t = time.time()
    while time.time() - t < idle:
        r = sorted(glob.glob(f'{d}/req_*.npy'), key=os.path.getmtime)
        if not r: time.sleep(1e-3); continue
        a = np.load(r[0], allow_pickle=False); tag = os.path.basename(r[0])[4:-4]; os.remove(r[0])
        if a[0] == -2.0: print('quit requested', flush=True); return
        try:
            model.reset(a[1:]) if a[0] < 0 else model.advance(a[0], a[1:]); out = model.fuel_avg()
        except Exception: traceback.print_exc(); out = np.array([np.nan])
        _save(f'{d}/rep_{tag}.npy', out); t = time.time()
    print('no request for', idle, 's: server stops', flush=True)
