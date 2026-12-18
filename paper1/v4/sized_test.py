import numpy as np, sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from opsolve import *
from scipy.io import loadmat
R48 = 33.4e3; R15 = {'both': 176.5e3, 'one': 175.3e3}   # resistance of bar 15 taken from the OTHER slip run
fe = {'both': 2.112, 'one': 2.338}
for mode in ['both', 'one']:
    P = load('op_t2_c2_%s.mat' % mode); Bm = loadmat('bars_t2_c2_%s.mat' % mode)
    HB, NB0, NBg = Bm['HB'], Bm['NB0'].ravel(), Bm['NBg'].ravel()
    out = path(P, 3.0, 0.005)
    lam = np.array([o[0] for o in out]); Nb = np.array([-(l * NB0 + NBg - HB.T @ (o[3] - P['kj'] * o[2])) for l, o in zip(lam, out)])
    def cross(col, R):
        i = np.where(Nb[:, col] >= R)[0]
        if len(i) == 0: return np.nan
        i = i[0]; return lam[i - 1] + (lam[i] - lam[i - 1]) * (R - Nb[i - 1, col]) / (Nb[i, col] - Nb[i - 1, col])
    l48 = cross(0, R48); l15 = cross(1, R15[mode])
    k = np.argmin(abs(lam - 2.0))
    print('%s: at lam 2.0 N48 %.1f kN, N15 %.1f kN | operator: bar 48 reaches 33.4 kN at %.3f, bar 15 reaches %.1f kN at %.3f -> predicted lam_u %.3f, governing %s (FE %.3f, bar 15)' % (
        mode, Nb[k, 0] / 1e3, Nb[k, 1] / 1e3, l48, R15[mode] / 1e3, l15, min(l48, l15), 'bar 48' if l48 < l15 else 'bar 15', fe[mode]))
# rigid reference: force per unit lam in the stick model
P = load('op_t2_c2_both.mat'); Bm = loadmat('bars_t2_c2_both.mat')
print('stick model per unit lam: N48 %.1f, N15 %.1f kN; gravity N48 %.1f N15 %.1f' % (-Bm['NB0'].ravel()[0] / 1e3, -Bm['NB0'].ravel()[1] / 1e3, -Bm['NBg'].ravel()[0] / 1e3, -Bm['NBg'].ravel()[1] / 1e3))
