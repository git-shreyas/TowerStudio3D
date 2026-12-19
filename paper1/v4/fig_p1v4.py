"""Figures of the operator-guided reduction (paper 1, v4). Run from paper1/v4/out after run_v4.sh:
    python3 -I ../fig_p1v4.py
Writes fig_operator.pdf, fig_legshare.pdf, fig_closure.pdf, fig_sized.pdf and fig_fragility.pdf."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.io import loadmat
from scipy.optimize import minimize
from opsolve import load, path, law, lam_at

C1, C2, C3, C4 = '#257de0', '#f47230', '#00b894', '#f2a600'
INK, GREY, LGREY = '#222222', '#7a7a7a', '#c8c8c8'
RAMP = ['#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']        # ordinal: free travel
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['DejaVu Serif'], 'font.size': 8, 'axes.labelsize': 8,
                     'axes.titlesize': 8, 'legend.fontsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'savefig.dpi': 300,
                     'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.5})
MM = 1 / 25.4; W2 = 140 * MM   # page text width of the manuscript is 137 mm

def tag(ax, s):
    ax.set_title(s, loc='left', fontweight='bold', x=-0.12)

def leeward(P):
    d = P['Xj'] - P['Xi']; xm = 0.5 * (P['Xi'][:, 0] + P['Xj'][:, 0]); nface = np.abs(d[:, 1]) > np.abs(d[:, 0])
    lee = np.where((P['grp'] == 3) & (P['pan'] == 1) & nface & (xm > 0))[0] + 1
    return np.isin(P['cm'], lee)

# ---------------- study tower: operator paths for every clearance
FE = {0: (7.702, 18.9, 125.0), 1: (7.414, 12.7, 128.5), 2: (7.177, 6.4, 132.0), 3: (7.055, 3.7, 133.6)}
paths = {}
for c in range(7):
    P = load('op_t1_c%d_both.mat' % c); paths[c] = (P, path(P, 8.0, 0.02))

# Figure 1: operator against FE, forces per unit load factor against free travel
fig, axs = plt.subplots(1, 2, figsize=(W2, 68 * MM))
d0 = np.arange(7) / 2
Nd, nw = [], []
for c in range(7):
    P, out = paths[c]; lam = FE[c][0] if c in FE else 7.2
    k = min(range(len(out)), key=lambda i: abs(out[i][0] - lam)); ic = leeward(P)
    Nd.append(np.mean(np.abs(out[k][3][ic])) / out[k][0] / 1e3); nw.append((out[k][1] + P['ng']) / out[k][0] / 1e3)
for ax, y, j, lab in [(axs[0], Nd, 1, r'Diagonal force $N_d/\lambda$ (kN)'), (axs[1], nw, 2, r'Leg wind force $n_w$ (kN)')]:
    ax.plot(d0, y, '-', color=C1, lw=1.4, label='operator (no fitting)', zorder=2)
    ax.plot([c / 2 for c in FE], [FE[c][j] for c in FE], 'o', ms=6, mfc='white', mec=C2, mew=1.4, label='finite elements', zorder=3)
    ax.set_xlabel(r'Free travel per connector $\delta_0$ (mm)'); ax.set_ylabel(lab); ax.set_xlim(-0.1, 3.1)
axs[1].axhline(122.9, color=GREY, lw=0.8, ls='--'); axs[1].text(3.05, 123.4, 'rigid joints', color=GREY, ha='right', fontsize=6.5)
axs[0].set_ylim(0, 21); axs[1].set_ylim(121, 136)
axs[0].legend(frameon=False, loc='upper right'); tag(axs[0], '(a)'); tag(axs[1], '(b)')
fig.tight_layout(); fig.savefig('fig_operator.pdf'); plt.close(fig)

# Figure 2: leg wind force along the load path
fig, ax = plt.subplots(figsize=(W2, 72 * MM))
ends = []
for col, c in zip(RAMP, [0, 1, 2, 3, 6]):
    P, out = paths[c]
    lam = np.array([o[0] for o in out]); y = np.array([(o[1] + P['ng']) / o[0] / 1e3 for o in out])
    m = lam >= 0.5
    ax.plot(lam[m], y[m], color=col, lw=1.3); ends.append([y[-1], c])
ends.sort(); ys = [e[0] for e in ends]
for i in range(1, len(ys)): ys[i] = max(ys[i], ys[i - 1] + 0.9)
for yy, (y0, c) in zip(ys, ends):
    ax.text(8.12, yy, r'$\delta_0$ = %g mm' % (c / 2), color=INK, fontsize=6.5, va='center')
ax.axhline(122.9, color=GREY, lw=0.8, ls='--'); ax.text(7.95, 122.3, 'rigid joints (finite elements)', color=GREY, fontsize=6.5, ha='right', va='top')
ax.set_xlim(0.5, 9.6); ax.set_xticks([1, 2, 3, 4, 5, 6, 7, 8])
ax.set_xlabel(r'Load factor $\lambda$'); ax.set_ylabel('Leg wind force per unit\nload factor (kN)'); ax.set_ylim(120.5, 135.5)
fig.tight_layout(); fig.savefig('fig_legshare.pdf'); plt.close(fig)

# Figure 3: closure
cases = [(20, 'op_t1_c0_both.mat', 7.702, 995, 1000, 1), (21, 'op_t1_c1_both.mat', 7.414, 987, 1000, 1),
         (13, 'op_t1_c2_both.mat', 7.177, 981, 1000, 1), (22, 'op_t1_c3_both.mat', 7.055, 976, 1000, 1),
         (14, 'op_t1_c2_one.mat', 7.518, 992, 1000, 1), (23, 'op_t1_c2_both_eta0.5.mat', 7.186, 981, 1000, 1),
         (24, 'op_t1_c2_both_eta1.0.mat', 7.214, 981, 1000, 1), (19, 'op_t1_c2_both.mat', 7.355, 1003, 1030, 0)]
cache = {}
def legjoint(fn, P):
    XJ = loadmat(fn)['XJ']; lb = int(P['legbar'][0]) - 1; J = [P['Xi'][lb], P['Xj'][lb]]
    return np.array([min(np.linalg.norm(x - j) for j in J) < 1e-3 for x in XJ])
def zf(ic, s): return 1e3 * np.sum(np.abs(s[ic])) / max(ic.sum(), 1)
data = []
for cse, fn, lu, Nf, ref, imp in cases:
    if fn not in cache:
        P = load(fn); out = path(P, 8.2, 0.02); cache[fn] = (P, out, legjoint(fn, P))
    P, out, ic = cache[fn]; k = min(range(len(out)), key=lambda i: abs(out[i][0] - lu))
    data.append((cse, zf(ic, out[k][2]), imp, Nf / ref, fn, lu, ref))
X = np.array([[d[1], d[2]] for d in data]); y = np.array([d[3] for d in data]); H = 4
def chi(w, X):
    W1 = w[:2 * H].reshape(H, 2); b1 = w[2 * H:3 * H]; W2_ = w[3 * H:4 * H]; b2 = w[4 * H]
    return 1 - X[:, 0] * np.log1p(np.exp(np.tanh(X @ W1.T + b1) @ W2_ + b2)) * 0.01
def fit(X, y, seed=0):
    rng = np.random.default_rng(seed); best = None
    for t in range(20):
        r = minimize(lambda w: np.mean((chi(w, X) - y) ** 2) * 1e4 + 1e-3 * np.sum(w ** 2), rng.normal(0, 0.5, 4 * H + 1), method='L-BFGS-B')
        if best is None or r.fun < best.fun: best = r
    return best.x
def lam_pred(fn, ref, imp, w):
    P, out, ic = cache[fn]
    for a, b in zip(out[:-1], out[1:]):
        fa = a[1] - ref * 1e3 * chi(w, np.array([[zf(ic, a[2]), imp]]))[0]; fb = b[1] - ref * 1e3 * chi(w, np.array([[zf(ic, b[2]), imp]]))[0]
        if fa < 0 <= fb: return a[0] + (b[0] - a[0]) * (-fa) / (fb - fa)
    return np.nan
w = fit(X, y)
loo, opo = [], []
for i, d in enumerate(data):
    msk = np.ones(len(data), bool); msk[i] = False; c0 = y[msk].mean()
    P_, out_, ic_ = cache[d[4]]; loo.append(lam_at(out_, d[6] * 1e3 * c0)); opo.append(lam_at(out_, d[6] * 1e3))
fig, axs = plt.subplots(1, 2, figsize=(W2, 72 * MM))
zz = np.linspace(0, 1.1, 100)
cc = y.mean(); cl = np.sum(X[:, 0] * (1 - y)) / np.sum(X[:, 0] ** 2)
axs[0].axhline(cc, color=C1, lw=1.4, label='constant (best left out)')
axs[0].plot(zz, 1 - cl * zz, color=GREY, lw=1.1, ls='--', label='linear in $z$')
axs[0].plot(zz, chi(w, np.c_[zz, np.ones_like(zz)]), color=C4, lw=1.1, ls=':', label='network, bows $L/1000$')
for d in data:
    axs[0].plot(d[1], d[3], 'o' if d[2] else 's', ms=6, mfc='white', mec=C2 if d[2] else C3, mew=1.4)
OFF = {20: (5, 2), 21: (5, 2), 14: (5, 2), 22: (6, -3), 19: (7, -3), 13: None, 23: None, 24: None}
for d in data:
    if OFF[d[0]]: axs[0].annotate(str(d[0]), (d[1], d[3]), xytext=OFF[d[0]], textcoords='offset points', fontsize=6, color=GREY)
axs[0].annotate('13, 23, 24', (0.80, 0.981), xytext=(-6, -11), textcoords='offset points', fontsize=6, color=GREY, ha='center')
axs[0].plot([], [], 'o', ms=6, mfc='white', mec=C2, mew=1.4, label='finite elements, bows (case)')
axs[0].plot([], [], 's', ms=6, mfc='white', mec=C3, mew=1.4, label='finite elements, perfect geometry')
axs[0].set_xlabel(r'Mean slip at the leg joints $z$ (mm)'); axs[0].set_ylabel(r'Leg resistance ratio $\chi=N_f/N_{f,\mathrm{rigid}}$')
axs[0].set_ylim(0.962, 1.002); axs[0].legend(frameon=False, loc='lower left', fontsize=6.5)
fe = np.array([d[5] for d in data])
lo, hi = 6.95, 7.85
axs[1].plot([lo, hi], [lo, hi], color=GREY, lw=0.8, ls='--')
axs[1].plot(fe, opo, 'o', ms=6, mfc='white', mec=C4, mew=1.4, label='operator, rigid leg resistance (mean error 2.1%)')
axs[1].plot(fe, loo, 'o', ms=6, color=C1, mec='white', mew=0.8, label='operator, constant correction left out (0.74%)')
axs[1].set_xlim(lo, hi); axs[1].set_ylim(lo, hi); axs[1].set_aspect('equal')
axs[1].set_xlabel(r'Finite-element $\lambda_u$'); axs[1].set_ylabel(r'Predicted $\lambda_u$'); axs[1].legend(frameon=False, loc='upper left', fontsize=6.3); axs[1].set_ylim(top=8.2)
tag(axs[0], '(a)'); tag(axs[1], '(b)')
fig.tight_layout(); fig.savefig('fig_closure.pdf'); plt.close(fig)

# Figure 4: sized tower, governing members along the load path
fig, axs = plt.subplots(1, 2, figsize=(W2, 72 * MM))
Bm = loadmat('bars_t2_c2_both.mat'); NB0r, NBgr = Bm['NB0'].ravel(), Bm['NBg'].ravel()
lr = np.linspace(0, 2.8, 50)
sty = {'rigid': (GREY, '--', 'connectors sticking'), 'both': (C1, '-', 'slip at both ends'), 'one': (C2, '-', 'slip at one end')}
series = {'rigid': (lr, np.c_[-(lr * NB0r[0] + NBgr[0]), -(lr * NB0r[1] + NBgr[1])])}
for mode in ['both', 'one']:
    P = load('op_t2_c2_%s.mat' % mode); B = loadmat('bars_t2_c2_%s.mat' % mode)
    HB, NB0, NBg = B['HB'], B['NB0'].ravel(), B['NBg'].ravel(); out = path(P, 2.8, 0.01)
    lam = np.array([o[0] for o in out]); Nb = np.array([-(l * NB0 + NBg - HB.T @ (o[3] - P['kj'] * o[2])) for l, o in zip(lam, out)])
    series[mode] = (lam, Nb[:, :2])
for j, (ax, R, ttl) in enumerate([(axs[0], 33.4, 'Windward horizontal L45$\\times$4, 16.5 m'), (axs[1], 175.9, 'Leeward leg L80$\\times$6, panel 4')]):
    for key in ['rigid', 'both', 'one']:
        c, ls, lab = sty[key]; lam, N = series[key]; ax.plot(lam, N[:, j] / 1e3, ls, color=c, lw=1.3, label=lab)
    if j == 0:
        ax.axhline(R, color=INK, lw=0.7, ls=':'); ax.text(0.05, R * 1.02, 'yielded at rigid peak, %.1f kN' % R, fontsize=6.5, color=INK, va='bottom')
    else:
        ax.axhspan(175.3, 176.5, color=LGREY, lw=0); ax.axhline(175.9, color=INK, lw=0.7, ls=':')
        ax.text(0.05, 180, 'fails with slip, 175.3 to 176.5 kN', fontsize=6.5, color=INK, va='bottom')
    ax.set_title(ttl); ax.set_xlabel(r'Load factor $\lambda$'); ax.set_ylabel('Compression (kN)'); ax.set_xlim(0, 2.8)
for lu, c in [(2.623, GREY), (2.112, C1), (2.338, C2)]:
    for ax in axs: ax.axvline(lu, color=c, lw=0.6, alpha=0.7)
axs[0].text(2.60, 2, r'FE $\lambda_u$', fontsize=6, color=GREY, ha='right', rotation=90, va='bottom')
axs[0].set_ylim(0, 60); axs[1].set_ylim(0, 230); axs[0].legend(frameon=False, loc='upper left', fontsize=6.5)
tag(axs[0], '(a)'); tag(axs[1], '(b)')
fig.tight_layout(); fig.savefig('fig_sized.pdf'); plt.close(fig)

# Figure 5: scatter of the joints (revision_checks.py scatter 400)
import re
lu = np.sort(np.load('scatter_400.npy')); p = (np.arange(len(lu)) + 0.5) / len(lu)
st = open('scatter.txt').read()
u_ref = float(re.search(r'reference .*?lam_u ([\d.]+)', st).group(1)); u_mean = float(re.search(r'sample means .*?lam_u ([\d.]+)', st).group(1))
fig, ax = plt.subplots(figsize=(W2, 70 * MM))
ax.step(lu, p, where='mid', color=C1, lw=1.4)
for x, lab, c in [(u_mean, 'uniform joints at the sample means', GREY), (u_ref, r'uniform joints, $\delta_0$ = 1 mm, $\eta$ = 0.25', C2)]:
    ax.axvline(x, color=c, lw=0.9, ls='--'); ax.text(x - 0.003, 0.5, lab, rotation=90, ha='right', va='center', fontsize=6.5, color=INK)
ax.set_xlabel(r'Collapse load factor $\lambda_u$ (leeward panel-4 leg at 176 kN)'); ax.set_ylabel('Cumulative fraction of samples'); ax.set_ylim(0, 1)
lo = min(lu[0], u_ref, u_mean) - 0.02; hi = max(lu[-1], u_ref, u_mean) + 0.02; ax.set_xlim(lo, hi)
fig.tight_layout(); fig.savefig('fig_fragility.pdf'); plt.close(fig)
print('mean LOO error (constant) %.2f%%, operator only %.2f%%' % (np.mean(np.abs(np.array(loo) / fe - 1)) * 100, np.mean(np.abs(np.array(opo) / fe - 1)) * 100))
