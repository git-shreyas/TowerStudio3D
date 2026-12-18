import numpy as np, sys
from scipy.optimize import minimize
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from opsolve import *
from scipy.io import loadmat
cases = [(20, 'op_t1_c0_both.mat', 7.702, 995, 1000, 1), (21, 'op_t1_c1_both.mat', 7.414, 987, 1000, 1),
 (13, 'op_t1_c2_both.mat', 7.177, 981, 1000, 1), (22, 'op_t1_c3_both.mat', 7.055, 976, 1000, 1),
 (14, 'op_t1_c2_one.mat', 7.518, 992, 1000, 1), (23, 'op_t1_c2_both_eta0.5.mat', 7.186, 981, 1000, 1),
 (24, 'op_t1_c2_both_eta1.0.mat', 7.214, 981, 1000, 1), (19, 'op_t1_c2_both.mat', 7.355, 1003, 1030, 0)]
def legjoint_idx(fn, P):
    XJ = loadmat(fn)['XJ']; lb = int(P['legbar'][0]) - 1
    J = [P['Xi'][lb], P['Xj'][lb]]
    return np.array([min(np.linalg.norm(x - j) for j in J) < 1e-3 for x in XJ])
def zfeat(P, ic, s):
    return 1e3 * np.sum(np.abs(s[ic])) / max(ic.sum(), 1)       # mean slip (mm) of connectors seated at the leg joints
data = []; cache = {}
for cse, fn, lu, Nf, ref, imp in cases:
    if fn not in cache:
        P = load(fn); out = path(P, 8.2, 0.02); cache[fn] = (P, out, legjoint_idx(fn, P))
    P, out, ic = cache[fn]
    k = min(range(len(out)), key=lambda i: abs(out[i][0] - lu))
    data.append((cse, zfeat(P, ic, out[k][2]), imp, Nf / ref, fn, lu, ref))
    print('case %d: %d leg-joint connectors, z = %.3f mm, chi = %.4f' % (cse, ic.sum(), data[-1][1], Nf / ref))
X = np.array([[d[1], d[2]] for d in data]); y = np.array([d[3] for d in data])
# operator-guided closure: chi = 1 - z * softplus(MLP(z, imp)); chi(0) = 1 by construction
H = 4
def unpack(w):
    W1 = w[:2 * H].reshape(H, 2); b1 = w[2 * H:3 * H]; W2 = w[3 * H:4 * H]; b2 = w[4 * H]; return W1, b1, W2, b2
def chi(w, X):
    W1, b1, W2, b2 = unpack(w); a = np.tanh(X @ W1.T + b1); g = a @ W2 + b2
    return 1 - X[:, 0] * np.log1p(np.exp(g)) * 0.01
def fit(X, y, seed=0, wd=1e-3):
    rng = np.random.default_rng(seed); best = None
    for t in range(20):
        w0 = rng.normal(0, 0.5, 4 * H + 1)
        r = minimize(lambda w: np.mean((chi(w, X) - y) ** 2) * 1e4 + wd * np.sum(w ** 2), w0, method='L-BFGS-B')
        if best is None or r.fun < best.fun: best = r
    return best.x
w = fit(X, y)
print('fit: rms error in chi %.4f' % np.sqrt(np.mean((chi(w, X) - y) ** 2)))
# leave-one-out: predict chi and the collapse factor through the operator
def lam_pred(fn, ref, imp, wfit):
    P, out, ic = cache[fn]
    for a, b in zip(out[:-1], out[1:]):
        fa = a[1] - ref * 1e3 * chi(wfit, np.array([[zfeat(P, ic, a[2]), imp]]))[0]
        fb = b[1] - ref * 1e3 * chi(wfit, np.array([[zfeat(P, ic, b[2]), imp]]))[0]
        if fa < 0 <= fb: return a[0] + (b[0] - a[0]) * (-fa) / (fb - fa)
    return np.nan
errs = []
for i, d in enumerate(data):
    m = np.ones(len(data), bool); m[i] = False; wl = fit(X[m], y[m], seed=i)
    lp = lam_pred(d[4], d[6], d[2], wl); errs.append(100 * (lp / d[5] - 1))
    print('LOO case %d: chi pred %.4f (FE %.4f); lam_u pred %.3f (FE %.3f, %+.2f%%)' % (d[0], chi(wl, X[i:i + 1])[0], d[3], lp, d[5], errs[-1]))
print('LOO collapse-factor error: mean |e| %.2f%%, max |e| %.2f%%' % (np.mean(np.abs(errs)), np.max(np.abs(errs))))
# operator only (chi = 1, i.e. leg resistance of rigid model)
for d in data:
    P, out, ic = cache[d[4]]; print('operator only case %d: lam %.3f (FE %.3f)' % (d[0], lam_at(out, d[6] * 1e3), d[5]))
np.save('closure_w.npy', w)
