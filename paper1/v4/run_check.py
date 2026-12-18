import numpy as np, sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from opsolve import *
Nf = 999.8e3   # FE rigid leg force at collapse (study tower)
fe_share = {0: 1.7, 1: 4.4, 2: 6.9, 3: 8.0}
fe_diag = {0: 18.9, 1: 12.7, 2: 6.4, 3: 3.7}
for mode in ['both', 'one']:
    for c in [0, 1, 2, 3, 4, 5, 6]:
        P = load('op_t1_c%d_%s.mat' % (c, mode))
        lref = (Nf + P['ng']) / (-P['n0'])
        out = path(P, 9.0, 0.02); lu = lam_at(out, Nf)
        # leeward panel-1 face diagonal connectors
        d = P['Xj'] - P['Xi']; xm = 0.5 * (P['Xi'][:, 0] + P['Xj'][:, 0]); nface = np.abs(d[:, 1]) > np.abs(d[:, 0])
        lee = np.where((P['grp'] == 3) & (P['pan'] == 1) & nface & (xm > 0))[0] + 1
        ic = np.isin(P['cm'], lee); k = min(range(len(out)), key=lambda i: abs(out[i][0] - lu)) if lu == lu else -1
        Nd = np.mean(np.abs(out[k][3][ic])) / out[k][0] / 1e3
        mx = max(o[5] for o in out); mit = max(o[4] for o in out)
        print('%s c%d (d0 %.1f mm): lam_ref %.3f lam_u %.3f share loss %.2f%% (FE %s) | lee diag |N|/lam %.1f kN (FE %s) | max it %d relres %.0e' % (
            mode, c, c / 2, lref, lu, 100 * (1 - lu / lref), fe_share.get(c, '-') if mode == 'both' else '-', Nd, fe_diag.get(c, '-') if mode == 'both' else '-', mit, mx))
