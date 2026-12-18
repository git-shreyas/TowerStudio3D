import numpy as np, sys, time
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from opsolve import *
from scipy.io import loadmat
rng = np.random.default_rng(2026)
R = {'48': 33.4e3, '15': 176.0e3}
out_rows = []
for mode in ['both']:
    P0 = load('op_t2_c2_%s.mat' % mode); Bm = loadmat('bars_t2_c2_%s.mat' % mode)
    HB, NB0, NBg = Bm['HB'], Bm['NB0'].ravel(), Bm['NBg'].ravel()
    Fy0 = P0['Fy'].copy(); eta0 = 0.25
    t0 = time.time()
    for k in range(int(sys.argv[1])):
        P = dict(P0); m = len(P0['kj'])
        P['gap'] = 0.5e-3 * rng.uniform(0, 3, m)            # clearance 0-3 mm per bolt group, free travel = half
        eta = rng.uniform(0.25, 1.0, m); P['Fy'] = Fy0 * eta / eta0
        out = path(P, 2.8, 0.01)
        lam = np.array([o[0] for o in out]); Nb = np.array([-(l * NB0 + NBg - HB.T @ (o[3] - P['kj'] * o[2])) for l, o in zip(lam, out)])
        lu = []
        for col, Rk in [(0, R['48']), (1, R['15']), (2, R['15'])]:
            i = np.where(Nb[:, col] >= Rk)[0]
            lu.append(np.nan if len(i) == 0 else lam[i[0] - 1] + (lam[i[0]] - lam[i[0] - 1]) * (Rk - Nb[i[0] - 1, col]) / (Nb[i[0], col] - Nb[i[0] - 1, col]))
        out_rows.append([np.nanmin(lu), int(np.nanargmin(lu)), np.mean(P['gap']) * 1e3, np.mean(eta)])
        if k % 20 == 0: print(k, out_rows[-1], '%.0f s' % (time.time() - t0), flush=True)
np.save('fragility_%s.npy' % sys.argv[1], np.array(out_rows))
a = np.array(out_rows)[:, 0]; print('n %d: lam_u mean %.3f sd %.3f, 5%% %.3f, 50%% %.3f, 95%% %.3f; governing leg in %.0f%%' % (len(a), a.mean(), a.std(), *np.percentile(a, [5, 50, 95]), 100 * np.mean(np.array(out_rows)[:, 1] > 0)))
