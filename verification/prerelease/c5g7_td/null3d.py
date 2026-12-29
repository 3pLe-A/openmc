"""EXTRA RUN, added after TD4-1 missed its limit in two windows: 3D null transient, rods never
move; same initial condition, k0, N, M, steps and code path (translation hook) as TD4-1."""
import sys, td2d as t
_c = t.case
t.case = lambda n: (dict(three_d=True), [float(t.HC)] * 200, 'tip') if n == 'TD4-null' else _c(n)
t.run('TD4-null', 200, 2000, 2, int(sys.argv[1]))
