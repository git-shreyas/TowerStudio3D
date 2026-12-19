"""Operator prediction of the collapse factor from code column curves alone (no input from the finite-element
collapse analyses). For every load step of the operator path, the force of every finite element is
N_e = lam*E0 + Eg - EH.T @ r (export_all.m); a member fails when its largest compression reaches its code
resistance (ASCE 10-15 or IS 802, no resistance factor) or its tension reaches the net-section resistance.
Rigid joints: connectors sticking (r = 0). Run from out/ after export_op.m and export_all.m:
    python3 -I ../code_predict.py"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.io import loadmat
from opsolve import load, path

FE = {(2, 'rigid'): (2.623, 'case 41'), (2, 'both'): (2.112, 'case 42'), (2, 'one'): (2.338, 'case 43'),
      (1, 'rigid'): (7.877, 'case 1'), (1, 'both'): (7.177, 'case 13'), (1, 'one'): (7.518, 'case 14')}

def desc(A, b):
    g = int(A['grp'][b]); xi, xj = A['Xi'][b], A['Xj'][b]; xm = 0.5 * (xi + xj)
    kind = {1: 'leg', 2: 'horizontal', 3: 'diagonal'}.get(g, 'group %d' % g)
    face = 'leeward' if xm[0] > 0.05 else ('windward' if xm[0] < -0.05 else 'side')
    if g == 1: face = 'leeward' if xm[0] > 0 else 'windward'
    return '%s %s, %s, z %.1f-%.1f m' % (face, kind, str(A['sec'][b]).strip(), min(xi[2], xj[2]), max(xi[2], xj[2]))

def member_util(A, Ne, Pc):
    nb = len(Pc); comp = np.zeros(nb); ten = np.zeros(nb)
    k = A['orig'] > 0   # redundant members (orig 0) belong to no bar
    np.maximum.at(comp, A['orig'][k] - 1, -Ne[k]); np.maximum.at(ten, A['orig'][k] - 1, Ne[k])
    uc = np.where(Pc > 0, comp / Pc, 0); ut = np.where(A['Pt'] > 0, ten / A['Pt'], 0)
    return np.maximum(uc, ut), comp

def predict(tw, mode, code):
    fm = 'both' if mode == 'rigid' else mode
    A = {k: v for k, v in loadmat('all_t%d_c2_%s.mat' % (tw, fm)).items() if not k.startswith('__')}
    for k in ['E0', 'Eg', 'orig', 'Pc_asce', 'Pc_is', 'Pt', 'grp', 'L0']: A[k] = np.ravel(A[k])
    A['orig'] = A['orig'].astype(int); A['sec'] = [s if isinstance(s, str) else str(np.ravel(s)[0]) for s in np.ravel(A['sec'])]
    if code == 'EN50341': A['Pc_en'] = np.ravel(loadmat('pc_en_t%d.mat' % tw)['Pc_en'])
    Pc = {'ASCE10': A['Pc_asce'], 'IS802': A['Pc_is'], 'EN50341': A.get('Pc_en')}[code]
    if mode == 'rigid':
        steps = [(l, np.zeros(A['EH'].shape[0])) for l in np.arange(0.01, 12.0, 0.01)]
    else:
        P = load('op_t%d_c2_%s.mat' % (tw, mode)); out = path(P, 12.0 if tw == 1 else 4.0, 0.01)
        steps = [(o[0], o[3] - P['kj'] * o[2]) for o in out]
    prev = None
    for lam, r in steps:
        Ne = lam * A['E0'] + A['Eg'] - A['EH'].T @ r
        u, comp = member_util(A, Ne, Pc); k = int(np.argmax(u))
        if u[k] >= 1:
            l0, u0 = prev if prev else (0, 0)
            lu = l0 + (lam - l0) * (1 - u0) / (u[k] - u0) if prev else lam
            return lu, k, desc(A, k), comp[k], Pc[k]
        prev = (lam, u[k])
    return np.nan, -1, '-', np.nan, np.nan

if __name__ == '__main__':
    for tw in [2, 1]:
        for code in ['ASCE10', 'IS802', 'EN50341']:
            for mode in ['rigid', 'both', 'one']:
                if not os.path.exists('all_t%d_c2_%s.mat' % (tw, 'both' if mode == 'rigid' else mode)): continue
                lu, k, d, N, R = predict(tw, mode, code); fe, case = FE[(tw, mode)]
                print('tower %d %-6s %-5s: predicted lam_u %.3f (FE %.3f, %s, %+.1f%%), governing bar %d: %s, %.1f kN of %.1f kN'
                      % (tw, code, mode, lu, fe, case, 100 * (lu / fe - 1), k + 1, d, N / 1e3, R / 1e3))
