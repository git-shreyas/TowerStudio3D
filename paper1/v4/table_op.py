import numpy as np, sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from opsolve import *
rows = [(20, 'op_t1_c0_both.mat', '0', 7.702, 18.9, 125.0), (21, 'op_t1_c1_both.mat', '0.5', 7.414, 12.7, 128.5),
        (13, 'op_t1_c2_both.mat', '1', 7.177, 6.4, 132.0), (22, 'op_t1_c3_both.mat', '1.5', 7.055, 3.7, 133.6),
        (None, 'op_t1_c4_both.mat', '2', None, None, None), (None, 'op_t1_c6_both.mat', '3', None, None, None)]
g = open('table_operator.tex', 'w'); txt = open('operator_study.txt', 'w')
for cse, fn, d0, lfe, ndfe, nwfe in rows:
    P = load(fn); out = path(P, 8.0, 0.01)
    lam_eval = lfe if lfe else 7.2
    k = min(range(len(out)), key=lambda i: abs(out[i][0] - lam_eval)); lam = out[k][0]
    d = P['Xj'] - P['Xi']; xm = 0.5 * (P['Xi'][:, 0] + P['Xj'][:, 0]); nface = np.abs(d[:, 1]) > np.abs(d[:, 0])
    lee = np.where((P['grp'] == 3) & (P['pan'] == 1) & nface & (xm > 0))[0] + 1
    ic = np.isin(P['cm'], lee); Nd = np.mean(np.abs(out[k][3][ic])) / lam / 1e3
    nw = (out[k][1] + P['ng']) / lam / 1e3
    sh = 100 * (1 - 122.9 / nw); shfe = 100 * (1 - 122.9 / nwfe) if nwfe else None
    f = lambda v, fmt: (fmt % v) if v is not None else '--'
    g.write('%s & %s & %.1f & %s & %.1f & %s & %.1f & %s\\\\\n' % (d0, f(cse, '%d'), Nd, f(ndfe, '%.1f'), nw, f(nwfe, '%.1f'), sh, f(shfe, '%.1f')))
    txt.write('d0 %s case %s at lam %.3f: diag %.2f (FE %s), n_w %.2f (FE %s), share %.2f%% (FE %s)\n' % (d0, cse, lam, Nd, ndfe, nw, nwfe, sh, shfe))
g.close(); txt.close(); print(open('operator_study.txt').read()); print(open('table_operator.tex').read())
