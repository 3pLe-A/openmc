"""Stop rule after the null case: mean of the whole 0-3 s must be 1 within 3 combined errors."""
import json, sys
import numpy as np, analyze_h as A
F, _ = A.mc('null'); x = F.mean(1); m, e = x.mean(), x.std(ddof=1) / len(x)**.5
dk = abs((A.pkc('null', drho=A.s0 / A.k0)[0] - 1).mean()); s = float(np.hypot(e, dk)); ok = bool(abs(m - 1) < 3 * s) and s < .025
json.dump(dict(mean=float(m), err=float(e), err_k0=float(dk), replicas=len(x), passed=ok), open(A.H + '/gate_null.json', 'w'))
print('null 0-3 s:', m, '+-', e, 'k0 part', dk, 'PASS' if ok else 'STOP'); sys.exit(0 if ok else 3)
