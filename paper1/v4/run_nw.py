import numpy as np, sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from opsolve import *
fe_nw = {c: 122.9 / (1 - s / 100) for c, s in {0: 1.7, 1: 4.4, 2: 6.9, 3: 8.0}.items()}
for c in range(7):
    P = load('op_t1_c%d_both.mat' % c); out = path(P, 8.0, 0.02)
    ng = -P['ng']
    row = []
    for lt in [4.0, 6.0, 7.2]:
        k = min(range(len(out)), key=lambda i: abs(out[i][0] - lt)); row.append((out[k][1] - ng) / out[k][0] / 1e3)
    print('c%d d0 %.1f: n_w at lam 4/6/7.2 = %.1f / %.1f / %.1f kN (stick n0 %.1f; FE at peak %s); Ng %.1f' % (c, c/2, *row, -P['n0']/1e3, '%.1f' % fe_nw[c] if c in fe_nw else '-', ng/1e3))
