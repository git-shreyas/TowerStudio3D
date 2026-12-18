"""Paper 1, v3: closed-form compatibility model of bolt slip in the face bracing.

Leg shortening imposes on each leeward-face diagonal of panel 1 a shortening D = a*lam, with a = |N_lin|/k_m from
the linear rigid-joint analysis (out/lin.txt).  The diagonal (axial stiffness k_m = EA/L) is in series with n_c
connectors; each sticks (k_j) up to the slip load F_s, then slides with stiffness alpha*k_j through the free
travel delta_0, then bears (k_b).  The force the diagonal releases goes to the leeward leg:
    n_w(lam) = n_w,rigid + sin(theta) * (|N_lin| - N(a*lam)/lam),
and the tower fails when the leg reaches its resistance:  lam_u = (N_fail - N_g) / n_w(lam_u)  (fixed point).
Writes out/model.txt."""
import math, re, sys, os
here = os.path.dirname(os.path.abspath(__file__))
E = 210e9; fy = 355e6
T = {}
for line in open(os.path.join(here, 'out', 'lin.txt')):
    g = lambda k: float(re.search(k + r' ([-0-9.e+]+)', line).group(1))
    t = int(g('tower'))
    T[t] = dict(mass=g('mass'), A=g(r'\| diag \S+ A')*1e-6, L=g(r'mm2 L'), th=math.radians(g(' th')), Nl=abs(g('Nlee'))*1e3,
                Al=g(r'\| leg \S+ A')*1e-6, r=g('rmin')*1e-3, nw=g(r'\| nw')*1e3, Ng=g(r'\| Ng')*1e3, Fs=g('Fs')*1e3,
                kj=g('kj'), kb=g('kb'), al=g('alpha'), mb=g('maxbolt')*1e3, ms=g('maxshear')*1e3, Vd=g('Vd')*1e3,
                diag=re.search(r'diag (\S+)', line).group(1), leg=re.search(r'leg (\S+)', line).group(1))

def cdef(N, d0, kj, kb, Fs, al):
    """deformation of one connector under a monotonic force N"""
    if N <= Fs: return N / kj
    s = (N - Fs) / (al * kj)
    if s <= d0: return Fs / kj + s
    return Fs / kj + d0 + (N - Fs - al * kj * d0) / (kb + al * kj)

def Ndiag(D, d0, nc, p, kb=None):
    kb = p['kb'] if kb is None else kb; km = E * p['A'] / p['L']
    if nc == 0: return km * D
    lo, hi = 0.0, km * D
    for _ in range(100):
        N = 0.5 * (lo + hi)
        if N / km + nc * cdef(N, d0, p['kj'], kb, p['Fs'], p['al']) > D: hi = N
        else: lo = N
    return N

def lam_u(p, d0, nc, Nf, kb=None):
    km = E * p['A'] / p['L']; a = p['Nl'] / km; lam = 5.0
    for _ in range(200):
        N = Ndiag(a * lam, d0, nc, p, kb) / lam
        nw = p['nw'] + math.sin(p['th']) * (p['Nl'] - N)
        lam = (Nf - p['Ng']) / nw
    return lam, N, nw

def chi_b(p, Lk):
    """EN 1993-1-1 flexural buckling, curve b, about the minor axis"""
    lb = Lk / p['r'] / (math.pi * math.sqrt(E / fy)); ph = 0.5 * (1 + 0.34 * (lb - 0.2) + lb * lb)
    return min(1.0, 1 / (ph + math.sqrt(ph * ph - lb * lb)))

out = open(os.path.join(here, 'out', 'model.txt'), 'w')
def pr(s=''): print(s); out.write(s + '\n')
Lseg = 2.164                         # lowest leg piece (same joint layout in both towers)
for t, p in T.items():
    km = E * p['A'] / p['L']; Npl = p['Al'] * fy
    pr('tower %d (%s, %.0f kg): panel-1 diagonal %s, k_m %.3g N/m, imposed shortening a = %.3f mm per unit lam; leg %s, '
       'N_pl %.1f kN; n_w %.1f kN, N_g %.1f kN, |N_lee| %.1f kN per unit lam (compatibility share %.1f%% of n_w)'
       % (t, 'study' if t == 1 else 'IS 802-sized', p['mass'], p['diag'], km, 1e3 * p['Nl'] / km, p['leg'], Npl / 1e3,
          p['nw'] / 1e3, p['Ng'] / 1e3, p['Nl'] / 1e3, 100 * math.sin(p['th']) * p['Nl'] / p['nw']))
    res = {'FE (0.946 N_pl)': 0.946 * Npl, 'EN 1993-1-1 b, K=0.7 (%.3f N_pl)' % chi_b(p, 0.7 * Lseg): chi_b(p, 0.7 * Lseg) * Npl,
           'EN 1993-1-1 b, K=1.0 (%.3f N_pl)' % chi_b(p, Lseg): chi_b(p, Lseg) * Npl}
    for nm, Nf in res.items():
        lr, _, _ = lam_u(p, 0, 0, Nf)
        row = []
        for lab, d0, nc, kb in [('one end, d0 1', 1e-3, 1, None), ('both, d0 0', 0, 2, None), ('0.5', 0.5e-3, 2, None), ('1', 1e-3, 2, None),
                                ('1.5', 1.5e-3, 2, None), ('2', 2e-3, 2, None), ('2.5', 2.5e-3, 2, None),
                                ('kb 1e8, d0 0', 0, 2, 1e8), ('kb 1e8, d0 1', 1e-3, 2, 1e8)]:
            l, N, nw = lam_u(p, d0, nc, Nf, kb); row.append('%s: %.3f (%.1f%%, N_d %.1f)' % (lab, l, 100 * (1 - l / lr), N / 1e3))
        Nr = p['Nl']; full = 100 * (1 - p['nw'] / (p['nw'] + math.sin(p['th']) * Nr))
        pr('  leg resistance %s = %.1f kN: rigid lam_u %.3f | %s | all released: %.1f%%' % (nm, Nf / 1e3, lr, ' | '.join(row), full))
        pr('    bolts: largest bolted-member force %.1f kN per unit lam (shear diagonals %.1f) reaches %.1f kN (design) at lam %.2f '
           '(shear %.2f), %.2f of lam_u; at lam_u the largest is %.1f kN'
           % (p['mb'] / 1e3, p['ms'] / 1e3, p['Vd'] / 1e3, p['Vd'] / p['mb'], p['Vd'] / p['ms'], p['Vd'] / p['mb'] / lr, lr * p['mb'] / 1e3))
# validation against the saved FE runs of the study tower (paper Table 5 and Table 2)
pr('\nvalidation, study tower, leg resistance from the rigid FE run (999.8 kN):')
p = T[1]; Nf = 999.8e3
FE = [('rigid', 0, 0, 22.6, 7.877), ('both, d0 0', 0, 2, 18.9, 7.702), ('both, d0 0.5', .5e-3, 2, 12.7, 7.414), ('both, d0 1', 1e-3, 2, 6.4, 7.177),
      ('both, d0 1.5', 1.5e-3, 2, 3.7, 7.055), ('one end, d0 1', 1e-3, 1, 14.0, 7.518)]
for lab, d0, nc, Nfe, lfe in FE:
    l, N, nw = lam_u(p, d0, nc, Nf)
    pr('  %-14s face diagonal %5.1f kN per unit lam (FE %5.1f); lam_u %.3f (FE %.3f); loss %4.1f%% (FE %4.1f%%)'
       % (lab, N / 1e3, Nfe, l, lfe, 100 * (1 - l / lam_u(p, 0, 0, Nf)[0]), 100 * (1 - lfe / 7.877)))
out.close()

# ---- LaTeX tables (tables/table_model.tex, tables/table_sized.tex)
td = os.path.join(here, 'tables'); os.makedirs(td, exist_ok=True)
f = lambda x, n=1: ('$%+.*f$' % (n, x)).replace('+', '') if x < 0 else '%.*f' % (n, x)
p = T[1]; Nf = 999.8e3; lr = lam_u(p, 0, 0, Nf)[0]
rows = [('rigid', '--', '6', 0, 0, None, 22.6, 7.877), ('both ends', '0', '6', 0, 2, None, 18.9, 7.702),
        ('both ends', '0.5', '6', .5e-3, 2, None, 12.7, 7.414), ('one end', '1', '6', 1e-3, 1, None, 14.0, 7.518),
        ('both ends', '1', '6', 1e-3, 2, None, 6.4, 7.177), ('both ends', '1.5', '6', 1.5e-3, 2, None, 3.7, 7.055),
        ('both ends', '2', '6', 2e-3, 2, None, None, None), ('both ends', '2.5', '6', 2.5e-3, 2, None, None, None),
        ('both ends', '0', '1', 0, 2, 1e8, None, None), ('both ends', '1', '1', 1e-3, 2, 1e8, None, None)]
with open(os.path.join(td, 'table_model.tex'), 'w') as g:
    for lab, d0s, kbs, d0, nc, kb, Nfe, lfe in rows:
        l, N, nw = lam_u(p, d0, nc, Nf, kb)
        fe_ = lambda v, n: '--' if v is None else '%.*f' % (n, v)
        g.write('%s & %s & %s & %.1f & %s & %.3f & %s & %.1f & %s\\\\\n' % (lab, d0s, kbs, N / 1e3, fe_(Nfe, 1), l, fe_(lfe, 3),
                100 * (1 - l / lr), '--' if lfe is None else '%.1f' % (100 * (1 - lfe / 7.877))))
    full = 100 * (1 - p['nw'] / (p['nw'] + math.sin(p['th']) * p['Nl']))
    g.write('\\midrule\nall force released & & & 0 & & %.3f & & %.1f & \\\\\n' % (lr * (1 - full / 100), full))
with open(os.path.join(td, 'table_sized.tex'), 'w') as g:
    P1, P2 = T[1], T[2]; km = lambda q: E * q['A'] / q['L']
    g.write('Steel mass (kg) & %.0f & %.0f\\\\\n' % (P1['mass'], P2['mass']))
    g.write('Panel-1 diagonal / base leg & %s / %s & %s / %s\\\\\n' % (P1['diag'], P1['leg'], P2['diag'], P2['leg']))
    g.write('Wind share of base leg $n_w$ (kN) & %.1f & %.1f\\\\\n' % (P1['nw'] / 1e3, P2['nw'] / 1e3))
    g.write('Leeward diagonal $|N|$ (kN) & %.1f & %.1f\\\\\n' % (P1['Nl'] / 1e3, P2['Nl'] / 1e3))
    g.write('Compatibility share $\\sin\\theta\\,|N|/n_w$ (\\%%) & %.1f & %.1f\\\\\n' % tuple(100 * math.sin(q['th']) * q['Nl'] / q['nw'] for q in (P1, P2)))
    g.write('Imposed shortening $a$ (mm) & %.3f & %.3f\\\\\n' % tuple(1e3 * q['Nl'] / km(q) for q in (P1, P2)))
    g.write('Loss with all compatibility force released (\\%%) & %.1f & %.1f\\\\\n' % tuple(100 * (1 - q['nw'] / (q['nw'] + math.sin(q['th']) * q['Nl'])) for q in (P1, P2)))
    for nm, fac in [('as in the FE model, $0.946N_{pl}$', None), ('EN 1993-1-1 curve b, $K=0.7$', 0.7), ('EN 1993-1-1 curve b, $K=1$', 1.0)]:
        g.write('\\midrule\n\\multicolumn{3}{@{}l}{Leg resistance %s}\\\\\n' % nm)
        v = []
        for q in (P1, P2):
            Np = q['Al'] * fy; Nf = 0.946 * Np if fac is None else chi_b(q, fac * Lseg) * Np
            l0 = lam_u(q, 0, 0, Nf)[0]; l1 = lam_u(q, 1e-3, 1, Nf)[0]; l2 = lam_u(q, 1e-3, 2, Nf)[0]
            v.append((Nf / 1e3, Nf / Np, l0, 100 * (1 - l1 / l0), 100 * (1 - l2 / l0), q['Vd'] / q['mb'], q['Vd'] / q['mb'] / l0))
        g.write('\\quad resistance (kN; fraction of $N_{pl}$) & %.0f; %.2f & %.0f; %.2f\\\\\n' % (v[0][0], v[0][1], v[1][0], v[1][1]))
        g.write('\\quad $\\lambda_u$, rigid & %.2f & %.2f\\\\\n' % (v[0][2], v[1][2]))
        g.write('\\quad loss, slip at one / both ends (\\%%) & %.1f / %.1f & %.1f / %.1f\\\\\n' % (v[0][3], v[0][4], v[1][3], v[1][4]))
        g.write('\\quad first bolt group at design resistance, $\\lambda$ (fraction of $\\lambda_u$) & %.2f (%.2f) & %.2f (%.2f)\\\\\n' % (v[0][5], v[0][6], v[1][5], v[1][6]))
