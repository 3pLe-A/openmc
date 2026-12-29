import json, os, numpy as np, pk_feedback as pf
s = json.load(open(os.path.expandvars("$OPENMC_TD_ROOT/basic/v4_ce_pincell/summary.json")))
b, l = np.array(s["beta_i"]), np.array(s["lambda_i"]); beta = b.sum(); Lam = 2.18e-5
print("beta", beta, "lambda", l.round(4))
T = np.unique(np.concatenate([np.linspace(0, .005, 11), np.linspace(.005, .05, 19)]))
q0, alpha = 2.0e4, -2.5e-5
for rb in (0.6, 0.7, 0.8):
    for sc in (1.0, 0.2, 0.1):
        on = pf.run(T, rb*beta, alpha, b, l, Lam, q0, rhocp_scale=sc, h=5e-5)
        off = pf.run(T, rb*beta, alpha, b, l, Lam, q0, rhocp_scale=sc, feedback=False, h=5e-5)
        print(f"rho={rb}b scale={sc}: n_end on/off = {on['n_avg'][-1]:.3f}/{off['n_avg'][-1]:.3f}"
              f"  dTf={on['T_end'][-1]-on['T0']:.1f} K  peak {on['n_avg'].max():.2f}")
