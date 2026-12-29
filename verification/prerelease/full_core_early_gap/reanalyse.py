"""Re-analysis of the existing BEAVRS transients; no new transport.
Errors = scatter between replicas. PK = static-k point kinetics as in test I."""
import glob, json, os, sys
import numpy as np, h5py
F0D = os.path.expandvars('$OPENMC_TD_ROOT/prerelease/full_core_feedback'); sys.path.insert(0, F0D)
import pkfc, core
OUT = os.path.dirname(os.path.abspath(__file__))
E = {n: dict(np.load(f'{F0D}/eig/{n}/result.npz')) for n in ('k0', 'k1', 'k1b', 'k1_p100', 'k1b_p100', 'k1_p200', 'ic')}
c = json.load(open(f'{F0D}/tr/off_fd_s301/cfg.json')); t = np.array(c['times']); dt = np.diff(t); q0 = np.array(c['q0']); T0 = np.array(c['T0']); F0 = c['F0']
fu = E['k0']['fuelled']; npn = E['k0']['npins']
def load(case):
    d = [np.load(f) for f in sorted(glob.glob(f'{F0D}/tr/{case}_*_s???/regions.npz'))]
    return np.concatenate([x['F'][..., fu] for x in d]) / F0
D = {k: load(k) for k in ('null', 'off', 'mean', 'space')}
W = [(0, .005), (0, .02), (.02, .05), (.05, .1), (0, .1), (.1, .2), (.2, .3)]
def win(F):
    o = []
    for a, b in W:
        m = (t[:-1] >= a - 1e-9) & (t[1:] <= b + 1e-9); o.append((F[..., m] * dt[m]).sum(-1) / dt[m].sum())
    return np.stack(o, -1)
ms = lambda x: (x.mean(0), x.std(0, ddof=1) / len(x)**.5)
k = lambda n: float(E[n]['k'][0])
def pkref(mode, k1, kp, dT):
    p = E['k1']['P']; ps = p / p.sum(); w = ps**2 / npn; w /= w.sum(); k0 = k('k0')
    a1 = (k0 / k1 - k0 / kp) / (w * (np.sqrt(T0 + dT) - np.sqrt(T0))).sum()
    return pkfc.run(t, 1 - k0 / k1, a1, E['k1']['beta_i'], E['k1']['lam_i'], float(E['k1']['Lambda'][0]), q0, p, npn, T0, mode, amp=float(E['k1']['F0'] / E['k0']['F0']), sub=5)[0]
REF = {'as judged (k1,+100)': (k('k1'), k('k1_p100'), 100.), 'settled (k1b,+200)': (k('k1b'), k('k1_p200'), 200.)}
R = {}
print('windows', W)
for rn, a in REF.items():
    b = 1e5 * (1 - k('k0') / a[0]); print(f'\n== PK reference {rn}: rod worth {b:.0f} pcm = {b/1e5/float(E["k1"]["beta"][0]):.3f} beta')
    for m in ('off', 'mean', 'space'):
        p = win(pkref(m, *a)); x, s = ms(win(D[m].sum(-1))); print(f'{m:6s} n={len(D[m])} MC/PK-1 %', np.round(100 * (x / p - 1), 1), '+-', np.round(100 * s / p, 1), 'PK', np.round(p, 2)); R[f'{rn}|{m}'] = [(x / p - 1).tolist(), (s / p).tolist()]
# sensitivity of PK to rho, beta
for nm, kk in (('rho+10pcm', dict(k1=k('k1b') + 1e-4)),):
    p = win(pkref('off', k('k1b'), k('k1_p200'), 200.)); q = win(pkref('off', kk['k1'], k('k1_p200') + 1e-4, 200.)); print('PK change for', nm, np.round(100 * (q / p - 1), 1), '%')
# maps
def amap(x):  # region vector -> assembly map (iy, ix), y upwards
    f = np.zeros(x.shape[:-1] + (1800,)); f[..., fu] = x; return f.reshape(x.shape[:-1] + (8, 15, 15)).sum(-3)
s0 = amap(E['k0']['P'] / E['k0']['P'].sum()); s1 = amap(E['k1']['P'] / E['k1']['P'].sum())
r = np.divide(s1, s0, out=np.zeros_like(s0), where=s0 > 0); i = np.argsort(r.ravel())[::-1][:6]
print('\nlargest static share ratio after/before (iy,ix):', [(int(j // 15), int(j % 15), round(float(r.ravel()[j]), 2)) for j in i])
y = np.arange(15) - 7.
tilt = lambda a: (a * y[:, None]).sum((-1, -2)) / a.sum((-1, -2))              # first moment along y, assembly pitches
half = lambda a: a[..., :7, :].sum((-1, -2)) / a.sum((-1, -2))                  # share of the half with the withdrawn rods
xt = lambda a: (a * y[None, :]).sum((-1, -2)) / a.sum((-1, -2))
print('lower-half share static before/after', half(s0), half(s1), ' tilt_y', tilt(s0), tilt(s1), ' tilt_x', xt(s0), xt(s1))
for m in D:
    Y = win(np.moveaxis(amap(D[m]), 1, -1)); Y = np.moveaxis(Y, -1, 1)
    f = (half(Y) - half(s0)) / (half(s1) - half(s0)); a, s = ms(f); print(f'{m:6s} static tilt reached (0=before,1=after)', np.round(a, 3), '+-', np.round(s, 3)); R['tilt|' + m] = [a.tolist(), s.tolist()]
# shared starting state against the long static run
f = h5py.File(F0D + '/eig/ic/initial_condition.h5'); P = core.PITCH; h = 7.5 * P
def bank(b):
    ix = np.floor((b['x'] + h) / P).astype(int); iy = np.floor((b['y'] + h) / P).astype(int); g = (ix >= 0) & (ix < 15) & (iy >= 0) & (iy < 15)
    a = np.zeros((15, 15)); np.add.at(a, (iy[g], ix[g]), b['wgt'][g]); return a / a.sum()
pc = f['precursors'][:]; nb = f['neutrons'][:]
for n, a in (('k0 fission', s0), ('ic-run fission', amap(E['ic']['P'] / E['ic']['P'].sum())), ('precursors', bank(pc)), ('neutrons', bank(nb))):
    print(f'{n:15s} lower half {half(a):.4f}  tilt_y {tilt(a):+.4f}  tilt_x {xt(a):+.4f}  (3,11)+(3,3) share {a[3,11]+a[3,3]:.5f}  mirror (11,11)+(11,3) {a[11,11]+a[11,3]:.5f}')
print('counting error of half share', .5 / len(pc)**.5, ' weight spread', pc['wgt'].std() / pc['wgt'].mean())
z = np.histogram(pc['z'], np.linspace(core.Z0, core.Z1, 9), weights=pc['wgt'])[0]; z0 = np.zeros(1800); z0[fu] = E['k0']['P']; z0 = z0.reshape(8, 225).sum(1)
print('axial precursors/k0', np.round(z / z.sum() / (z0 / z0.sum()), 3)); json.dump(R, open(OUT + '/reanalysis.json', 'w'), indent=1)
