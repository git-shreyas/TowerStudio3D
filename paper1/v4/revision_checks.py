"""Checks added in the revision of the operator-guided paper (run from out/ after run_v4.sh and export_all.m):
  python3 -I ../revision_checks.py closure     leave-one-out of the leg-resistance correction: constant, linear in z
                                               and the neural closure, all through the operator
  python3 -I ../revision_checks.py reversal    connectors whose slip reverses along the operator paths
  python3 -I ../revision_checks.py scatter N   N random-joint samples of the sized tower against uniform joints at the
                                               same mean free travel and preload (leg-governed failure)"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.io import loadmat
from scipy.optimize import minimize
from opsolve import load, path, lam_at

what = sys.argv[1]

if what == 'closure':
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
        data.append(dict(case=cse, z=zf(ic, out[k][2]), imp=imp, chi=Nf / ref, fn=fn, lu=lu, ref=ref))
    H = 4
    def nn(w, z, imp):
        W1 = w[:2 * H].reshape(H, 2); b1 = w[2 * H:3 * H]; W2 = w[3 * H:4 * H]; b2 = w[4 * H]
        X = np.c_[np.atleast_1d(z), np.atleast_1d(imp)]
        return 1 - X[:, 0] * np.log1p(np.exp(np.tanh(X @ W1.T + b1) @ W2 + b2)) * 0.01
    def fit(kind, tr, seed=0):
        z = np.array([d['z'] for d in tr]); im = np.array([d['imp'] for d in tr]); y = np.array([d['chi'] for d in tr])
        if kind == 'constant': c = y.mean(); return lambda z_, i_: c + 0 * np.atleast_1d(z_)
        if kind == 'linear': c = np.sum(z * (1 - y)) / np.sum(z * z); return lambda z_, i_: 1 - c * np.atleast_1d(z_)
        rng = np.random.default_rng(seed); best = None
        for t in range(20):
            r = minimize(lambda w: np.mean((nn(w, z, im) - y) ** 2) * 1e4 + 1e-3 * np.sum(w ** 2), rng.normal(0, 0.5, 4 * H + 1), method='L-BFGS-B')
            if best is None or r.fun < best.fun: best = r
        return lambda z_, i_: nn(best.x, z_, i_)
    def lam_pred(d, f):
        P, out, ic = cache[d['fn']]
        g = [o[1] - d['ref'] * 1e3 * f(zf(ic, o[2]), d['imp'])[0] for o in out]
        for i in range(1, len(out)):
            if g[i - 1] < 0 <= g[i]: return out[i - 1][0] + (out[i][0] - out[i - 1][0]) * (-g[i - 1]) / (g[i] - g[i - 1])
        return np.nan
    print('case  z (mm)  chi_FE   FE lam_u  operator only   constant   linear in z   neural (2 inputs)')
    res = {k: [] for k in ['op', 'constant', 'linear', 'neural']}
    for i, d in enumerate(data):
        tr = [e for j, e in enumerate(data) if j != i]
        lp = {'op': lam_at(cache[d['fn']][1], d['ref'] * 1e3)}
        for kind in ['constant', 'linear', 'neural']: lp[kind] = lam_pred(d, fit(kind, tr, seed=i))
        for k in res: res[k].append(100 * (lp[k] / d['lu'] - 1))
        print('%4d  %.3f   %.4f   %.3f    %+.2f%%        %+.2f%%    %+.2f%%       %+.2f%%' % (d['case'], d['z'], d['chi'], d['lu'], *[res[k][-1] for k in ['op', 'constant', 'linear', 'neural']]))
    for k in res: print('%-9s leave-one-out error: mean |e| %.2f%%, max |e| %.2f%%' % (k, np.mean(np.abs(res[k])), np.max(np.abs(res[k]))))
    zs = np.array([d['z'] for d in data]); cs = np.array([d['chi'] for d in data])
    print('rank correlation of z and 1 - chi (Spearman): %.2f' % np.corrcoef(np.argsort(np.argsort(zs)), np.argsort(np.argsort(1 - cs)))[0, 1])

elif what == 'reversal':
    for fn, lmax in [('op_t1_c0_both.mat', 7.7), ('op_t1_c1_both.mat', 7.5), ('op_t1_c2_both.mat', 7.2), ('op_t1_c3_both.mat', 7.1),
                     ('op_t1_c2_one.mat', 7.6), ('op_t2_c2_both.mat', 2.12), ('op_t2_c2_one.mat', 2.34)]:
        P = load(fn); out = path(P, lmax, 0.01); S = np.array([o[2] for o in out])
        dy = P['Fy'] / P['kj']                                   # slip at which the friction force is reached
        peak = np.maximum.accumulate(np.abs(S), axis=0); back = (peak - np.abs(S)).max(axis=0)
        n = int(np.sum(back > dy))                               # unloading from a peak of |s| by more than the stick slip
        print('%-26s to lam %.2f: %d of %d connectors unload by more than their stick slip (largest unloading %.3f mm, stick slip %.3f mm)'
              % (fn, lmax, n, S.shape[1], 1e3 * back.max(), 1e3 * np.median(dy)))

elif what == 'scatter':
    rng = np.random.default_rng(2026); n = int(sys.argv[2]); R15 = 176.0e3
    P0 = load('op_t2_c2_both.mat'); Bm = loadmat('bars_t2_c2_both.mat')
    HB, NB0, NBg = Bm['HB'], Bm['NB0'].ravel(), Bm['NBg'].ravel(); Fy0 = P0['Fy'].copy(); m = len(P0['kj'])
    def lam_leg(gap, eta):
        P = dict(P0); P['gap'] = gap; P['Fy'] = Fy0 * eta / 0.25; out = path(P, 2.8, 0.01)
        lam = np.array([o[0] for o in out]); N = np.array([-(l * NB0 + NBg - HB.T @ (o[3] - P['kj'] * o[2])) for l, o in zip(lam, out)])
        Nl = N[:, 1:3].max(axis=1); i = np.where(Nl >= R15)[0][0]
        return lam[i - 1] + (lam[i] - lam[i - 1]) * (R15 - Nl[i - 1]) / (Nl[i] - Nl[i - 1])
    ref = lam_leg(np.full(m, 1.0e-3), np.full(m, 0.25)); mean = lam_leg(np.full(m, 0.75e-3), np.full(m, 0.625))
    print('uniform joints, reference (free travel 1 mm, eta 0.25): lam_u %.3f' % ref)
    print('uniform joints at the sample means (free travel 0.75 mm, eta 0.625): lam_u %.3f' % mean)
    for g, e in [(0.75e-3, 0.25), (1.0e-3, 0.625)]: print('uniform joints, free travel %.2f mm, eta %.3f: lam_u %.3f' % (g * 1e3, e, lam_leg(np.full(m, g), np.full(m, e))))
    a = np.array([lam_leg(0.5e-3 * rng.uniform(0, 3, m), rng.uniform(0.25, 1.0, m)) for k in range(n)])
    np.save('scatter_%d.npy' % n, a)
    print('%d random-joint samples (free travel U(0, 1.5) mm, eta U(0.25, 1.0) per connector): mean %.3f sd %.3f, 5%% %.3f, 95%% %.3f; mean - uniform-at-means %+.3f'
          % (n, a.mean(), a.std(), *np.percentile(a, [5, 95]), a.mean() - mean))
