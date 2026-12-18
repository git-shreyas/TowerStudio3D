"""Paper 1 v2: LaTeX rows of the leg, mechanism and bolt-group tables, from the saved runs (paper1/out) and the
gravity states of p1v2_grav.m (out/gravNN.txt). Run: python -I p1v2_tables.py [<repo> <outdir>]  (defaults: ../.. and tables)"""
import sys, os, re, math
import numpy as np, scipy.io as sio
here = os.path.dirname(os.path.abspath(__file__))
repo = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, '..', '..')
outdir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, 'tables')
OD = os.path.join(here, 'out')
ld = lambda c: sio.loadmat(os.path.join(repo, 'paper1', 'out', 'case%02d.mat' % c), squeeze_me=True, struct_as_record=False)['S']
G = {}
for f in os.listdir(OD):
    m = re.match(r'grav(\d\d)\.txt$', f)
    if m:
        s = open(os.path.join(OD, f)).readline().split('|')
        G[int(m.group(1))] = dict(Np=float(s[3].split()[1]), Ng=float(s[4].split()[1]), w=float(s[5].split()[-2]))
names = {5: 'rigid, perfect geometry', 1: 'rigid, bows $L/1000$ (reference)', 6: 'rigid, bows $L/500$',
         8: 'rigid, first mode $L/1000$', 7: 'rigid, bows $L/1000$ outwards', 9: 'rigid, concentric',
         10: 'rigid, X not bolted at crossing', 14: 'slip at one end', 13: 'slip at both ends',
         19: 'slip at both ends, perfect geometry', 20: 'slip, $\\delta_0=0$', 21: 'slip, $\\delta_0=0.5$~mm',
         22: 'slip, $\\delta_0=1.5$~mm', 23: 'slip, $\\eta=0.5$', 24: 'slip, $\\eta=1.0$',
         11: 'rigid, no redundants', 25: 'slip, no redundants'}
w1 = -G[1]['w']
rows = []
for c in [5, 1, 6, 8, 7, 9, 10, 14, 13, 19, 20, 21, 22, 23, 24, 11, 25]:
    S = ld(c); g = G[c]
    lg = np.where(np.asarray(S.grp) == 1)[0]; k = lg[np.argmin(S.mem.N[lg])]
    npl = float(S.area[k]) * 355e6 / 1e3
    ch = 100 * (-g['w'] / w1 - 1); ch = '$0.0$' if abs(ch) < 0.05 else '$%+.1f$' % ch
    rows.append('%d & %s & %.3f & %.0f & %.3f & %.1f & %.1f & %s\\\\' % (c, names[c], S.lam_u, -g['Np'], -g['Np'] / npl, -g['Ng'], -g['w'], ch))
open(os.path.join(outdir, 'table_legs.tex'), 'w').write('\n'.join(rows) + '\n')
# mechanism: panel-1 diagonals by face, and the base leg
P = sio.loadmat(os.path.join(OD, 'p1v2_post.mat'), squeeze_me=True, struct_as_record=False)['P']
F = np.asarray(P.face); th = math.radians(float(P.th1))
lab = {1: ('rigid', '--'), 20: ('both ends', '0'), 14: ('one end', '1'), 21: ('both ends', '1'), 13: ('both ends', '2'), 22: ('both ends', '3')}
rows = []
for c in [1, 20, 14, 21, 13, 22]:
    S = ld(c); lee, wnd, par = F[c - 1, 0, :]
    dv = (F[c - 1, 0, 0] - F[0, 0, 0]) * math.sin(th)
    rows.append('%d & %s & %s & %.3f & $%.1f$ & $%+.1f$ & %.1f & %.1f & %.1f & %.1f\\\\' % (c, lab[c][0], lab[c][1], S.lam_u, lee, wnd, par, dv if c != 1 else 0.0, -G[c]['w'], -G[c]['w'] - w1))
open(os.path.join(outdir, 'table_mech.tex'), 'w').write('\n'.join(rows) + '\n')
# bolt groups
B = np.asarray(P.bolt)
lab2 = {1: 'rigid', 20: 'slip, $\\delta_0=0$', 14: 'slip at one end', 21: 'slip, $\\delta_0=0.5$~mm', 13: 'slip at both ends', 22: 'slip, $\\delta_0=1.5$~mm', 11: 'rigid, no redundants', 25: 'slip, no redundants'}
rows = []
for c in [1, 20, 14, 21, 13, 22, 11, 25]:
    lu, mx, n1, n2, n3, nt = B[c - 1]
    rows.append('%d & %s & %.3f & %.0f & %.1f & %d & %d & %d\\\\' % (c, lab2[c], lu, mx, mx / lu, n1, n2, n3))
open(os.path.join(outdir, 'table_bolts.tex'), 'w').write('\n'.join(rows) + '\n')
print(open(os.path.join(outdir, 'table_legs.tex')).read()); print(open(os.path.join(outdir, 'table_mech.tex')).read()); print(open(os.path.join(outdir, 'table_bolts.tex')).read())
