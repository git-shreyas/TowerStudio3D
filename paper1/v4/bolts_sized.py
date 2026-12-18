import numpy as np, sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from opsolve import *
Vd = 75.4e3
for tw, fn, lu in [(2, 'op_t2_c2_both.mat', 2.112), (2, 'op_t2_c2_one.mat', 2.338), (1, 'op_t1_c2_both.mat', 7.177)]:
    P = load(fn); out = path(P, lu + 0.02, 0.01)
    lam = np.array([o[0] for o in out]); qmax = np.array([np.max(np.abs(o[3])) for o in out])
    i = np.where(qmax >= Vd)[0]; lv = lam[i[0]] if len(i) else np.nan
    k = np.argmin(abs(lam - lu))
    print('%s: at FE lam_u %.3f max connector force %.1f kN (%d groups above %.1f kN); first group at Vd at lam %.3f (%.2f lam_u)' % (fn, lu, qmax[k] / 1e3, np.sum(np.abs(out[k][3]) >= Vd), Vd / 1e3, lv, lv / lu))
