import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.io import loadmat
from opsolve import load, path
A = loadmat('all_t2_c2_both.mat'); orig = A['orig'].ravel().astype(int); E0 = A['E0'].ravel(); Eg = A['Eg'].ravel(); EH = A['EH']
def comp(bar, lam, r): e = orig == bar; return np.max(-(lam * E0[e] + Eg[e] - EH[:, e].T @ r))
z = np.zeros(EH.shape[0])
for bar in [15, 14, 48]:
    print('bar %d sticking: compression per unit lam %.1f kN, gravity %.1f kN' % (bar, (comp(bar, 1, z) - comp(bar, 0, z)) / 1e3, comp(bar, 0, z) / 1e3))
for R in [175.3e3, 176.5e3, 180.4e3]:
    l = (R - comp(15, 0, z)) / (comp(15, 1, z) - comp(15, 0, z)); print('sticking: bar 15 reaches %.1f kN at lam %.3f' % (R / 1e3, l))
l48 = (33.4e3 - comp(48, 0, z)) / (comp(48, 1, z) - comp(48, 0, z)); print('sticking: bar 48 reaches 33.4 kN at lam %.3f' % l48)
for mode, lu in [('both', 2.112), ('one', 2.338)]:
    P = load('op_t2_c2_%s.mat' % mode); out = path(P, lu, 0.01); o = out[-1]; r = o[3] - P['kj'] * o[2]
    Ag = loadmat('all_t2_c2_%s.mat' % mode); e = Ag['orig'].ravel().astype(int) == 15
    N = np.max(-(o[0] * Ag['E0'].ravel()[e] + Ag['Eg'].ravel()[e] - Ag['EH'][:, e].T @ r)); g = np.max(-Ag['Eg'].ravel()[e])
    print('%s: operator at lam %.3f: bar 15 %.1f kN, wind part per unit lam %.1f kN' % (mode, o[0], N / 1e3, (N - g) / o[0] / 1e3))
for c, lu, N in [(41, 2.623, 180.4), (42, 2.112, 175.3), (43, 2.338, 176.5)]:
    print('FE case %d: bar 15 wind part per unit lam %.1f kN (gravity %.1f)' % (c, (N - comp(15, 0, z) / 1e3) / lu, comp(15, 0, z) / 1e3))
