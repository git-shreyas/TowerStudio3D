"""LaTeX table of all collapse cases from out/caseNN.mat -> tables/table_cases.tex
Also prints a plain summary (python -I tab_p1.py)."""
import os
import numpy as np
import scipy.io as sio

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
DST = os.path.join(HERE, 'tables', 'table_cases.tex')
GRP = {1: 'leg', 2: 'horizontal', 3: 'diagonal', 4: 'plan', 5: 'arm'}
BLOCKS = [
    ('Mesh (rigid joints)', [(2, '4 elements per member'), (1, '6 elements (reference)'), (3, '8 elements'), (4, '10 elements')]),
    ('Imperfection (rigid joints)', [(5, 'perfect geometry'), (6, r'bows $L/500$, signed'), (7, r'bows $L/1000$, outwards'),
                                    (8, r'first buckling mode, $L/1000$')]),
    ('Detailing (rigid joints)', [(9, 'concentric connections'), (10, 'X not bolted at the crossing'), (11, 'no redundant members')]),
    ('Joint slip', [(14, 'slip at one end'), (13, 'slip at both ends'), (17, 'both ends, 4 elements'), (18, 'both ends, 8 elements'),
                    (19, 'both ends, perfect geometry'), (25, 'both ends, no redundants')]),
    ('Joint parameters (slip at both ends)', [(20, 'clearance 0 mm'), (21, 'clearance 1 mm'), (22, 'clearance 3 mm'),
                                              (23, r'$\eta=0.5$'), (24, r'$\eta=1.0$')]),
    ('Broken conductor, LC3', [(12, 'rigid joints'), (15, 'slip at both ends')]),
    ('Load-step cap (rigid, 4 elements)', [(27, r'$\Delta\lambda\le0.10$'), (28, r'$\Delta\lambda\le0.025$'), (29, 'no cap')]),
    ('Bar model (ASCE 10 member capacities)', [(26, 'rigid joints'), (16, 'bolt slip')]),
]
BAR = (16, 26)


def load(ic):
    f = os.path.join(OUT, 'case%02d.mat' % ic)
    return sio.loadmat(f, squeeze_me=True, struct_as_record=False)['S'] if os.path.exists(f) else None


def gov(S):
    f = np.atleast_1d(np.asarray(S.fail, int))
    if f.size == 0:
        return '--'
    k = f[0] - 1
    orig = np.asarray(S.orig, int); grp = np.asarray(S.grp, int); sec = np.asarray(S.secname)
    return '%s %s' % (GRP.get(int(grp[k]), '?'), str(sec[k]).replace('x', r'$\times$'))


def dyn_list(S):
    d = getattr(S, 'dyn', [])
    if isinstance(d, np.ndarray):
        return list(d.ravel())
    return [d] if hasattr(d, 'lam') else []


def main():
    ref = {'LC2': load(1), 'LC3': load(12)}
    rows = []
    out = []
    for title, cases in BLOCKS:
        out.append(r'\multicolumn{7}{@{}l}{\emph{%s}}\\' % title)
        for ic, lab in cases:
            S = load(ic)
            if S is None:
                out.append(r'%d & %s & \multicolumn{5}{l}{\textcolor{red}{running}}\\' % (ic, lab))
                continue
            if ic in BAR:
                out.append(r'%d & %s & %.3f & -- & -- & -- & --\\' % (ic, lab, S.lam_u))
                rows.append((ic, lab, S.lam_u, np.nan, np.nan, '--', 'bar model', 0, 1, float(S.time)))
                continue
            R = ref['LC3' if ic in (12, 15) else 'LC2']
            if ic in (27, 28, 29):
                R = load(2)
            nset = sum(1 for d in dyn_list(S) if str(d.outcome).startswith('settled'))
            dv = 100 * (S.lam_u / R.lam_u - 1) if R is not None else None
            dl = '--' if R is None else ('$0.0$' if abs(dv) < 0.05 else '$%+.1f$' % dv)
            up = np.max(np.abs(np.asarray(S.u, float)[np.argmax(np.asarray(S.lam, float))]))
            l1 = '%.3f' % S.lam_first if abs(S.lam_first - S.lam_u) > 5e-4 else '='
            out.append(r'%d & %s & %.3f & %s & %.3f & %s & %s\\' % (ic, lab, S.lam_u, l1, S.lam_cr, dl, gov(S)))
            rows.append((ic, lab, S.lam_u, S.lam_first, S.lam_cr, dl, gov(S), nset, int(S.confirmed), float(S.time)))
    with open(DST, 'w') as fh:
        fh.write('\n'.join(out) + '\n')
    rq = []
    for ic in range(1, 30):
        S = load(ic)
        if S is not None and hasattr(S, "reeq") and np.size(S.reeq) > 0:
            rq.append(np.atleast_2d(np.asarray(S.reeq, float)))
    if rq:
        rq = np.vstack(rq)
        print('re-equilibrations: %d, all converged %s, iterations %d-%d, max residual %.2e'
              % (len(rq), bool(rq[:, 1].all()), rq[:, 2].min(), rq[:, 2].max(), rq[:, 3].max()))
    for r in rows:
        print('%2d %-36s lam_u %.3f first %.3f cr %.3f d %s%% gov %-22s settled %d conf %d %.0f s' % r)


LEGROWS = [(5, 'rigid, perfect geometry'), (1, r'rigid, bows $L/1000$ (reference)'), (6, r'rigid, bows $L/500$'),
           (8, r'rigid, first mode $L/1000$'), (7, r'rigid, bows $L/1000$ outwards'), (9, 'rigid, concentric'),
           (10, 'rigid, X not bolted at crossing'), (14, 'slip at one end'), (13, 'slip at both ends'),
           (19, 'slip at both ends, perfect geometry'), (20, 'slip, clearance 0 mm'), (21, 'slip, clearance 1 mm'),
           (22, 'slip, clearance 3 mm'), (23, r'slip, $\eta=0.5$'), (24, r'slip, $\eta=1.0$'),
           (11, 'rigid, no redundants'), (25, 'slip, no redundants')]
LEGDST = os.path.join(HERE, 'tables', 'table_legs.tex')


def legs():
    """most compressed leg piece at the collapse peak: force, force / squash load, force per unit load factor"""
    fy = 355e6
    ref = load(1)
    out = []
    for ic, lab in LEGROWS:
        S = load(ic)
        if S is None:
            out.append(r'%d & %s & \multicolumn{4}{l}{\textcolor{red}{running}}\\' % (ic, lab))
            continue
        N = np.asarray(S.mem.N, float); A = np.asarray(S.area, float); grp = np.asarray(S.grp, int)
        lg = np.where(grp == 1)[0]; k = lg[np.argmin(N[lg])]
        Nl = -N[k] / 1e3; r = Nl / (A[k] * fy / 1e3); n = Nl / S.lam_u
        if ref is not None:
            Nr = np.asarray(ref.mem.N, float); lr = np.where(np.asarray(ref.grp, int) == 1)[0]
            nr = -Nr[lr].min() / 1e3 / ref.lam_u
        out.append(r'%d & %s & %.3f & %.0f & %.3f & %.1f & $%+.1f$\\' % (ic, lab, S.lam_u, Nl, r, n, 100 * (n / nr - 1)))
        print('legs %2d %-40s lam %.3f N %.1f kN  N/Npl %.3f  N/lam %.2f  (%+.1f%%)' % (ic, lab, S.lam_u, Nl, r, n, 100 * (n / nr - 1)))
    with open(LEGDST, 'w') as fh:
        fh.write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
    legs()
