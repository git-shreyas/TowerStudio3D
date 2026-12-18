import sys, numpy as np
from scipy.io import loadmat
Z = loadmat('zbw.mat'); XZ = Z['x'].ravel(); ZZ = Z['z'].ravel(); DZ = np.gradient(ZZ, XZ)
def law(s, P):
    kj, Fy, gap, kbr, al = P['kj'], P['Fy'], P['gap'], P['kbr'], P['alpha']
    dy = Fy / kj; x = np.abs(s) / dy
    z = np.interp(x, XZ, ZZ) * np.sign(s); dz = np.interp(x, XZ, DZ) / dy
    w0 = 0.1 * gap + 1e-9; x1 = s - gap; x2 = -s - gap; s1 = np.sqrt(x1**2 + w0**2); s2 = np.sqrt(x2**2 + w0**2)
    Fb = kbr * (0.5 * (x1 + s1) - 0.5 * (x2 + s2)); dFb = kbr * (0.5 * (1 + x1 / s1) + 0.5 * (1 + x2 / s2))
    return al * kj * s + (1 - al) * Fy * z + Fb, al * kj + (1 - al) * Fy * dz + dFb
def load(fn):
    D = loadmat(fn); P = {k: D[k].ravel() for k in ['kj', 'Fy', 'gap', 'kbr']}; P['alpha'] = float(D['alpha'].ravel()[0])
    for k in ['C']: P[k] = D[k]
    for k in ['s0', 'sg', 'h', 'cm', 'grp', 'pan', 'legbar']: P[k] = D[k].ravel()
    for k in ['n0', 'ng']: P[k] = float(D[k].ravel()[0])
    P['Xi'], P['Xj'] = D['Xi'], D['Xj']; return P
def path(P, lmax=10.0, dl=0.02, Fscale=1.0):
    C, s0, sg, kj = P['C'], P['s0'], P['sg'], P['kj']; m = len(s0); s = np.zeros(m); out = []
    lam = 0.0
    while lam < lmax - 1e-12:
        lam += dl; rhs = lam * s0 + sg
        for it in range(100):
            N, dN = law(s, P); r = N - kj * s; F = s + C @ r - rhs
            if np.linalg.norm(F) < 1e-11 + 1e-10 * np.linalg.norm(rhs): break
            J = np.eye(m) + C * (dN - kj)[None, :]; ds = np.linalg.solve(J, F); t = 1.0
            for _ in range(40):
                sn = s - t * ds; Nn, _ = law(sn, P); Fn = sn + C @ (Nn - kj * sn) - rhs
                if np.linalg.norm(Fn) < np.linalg.norm(F): break
                t *= 0.5
            s = sn
        N, _ = law(s, P); r = N - kj * s
        Nleg = -(lam * P['n0'] + P['ng'] - P['h'] @ r)        # compression positive
        out.append((lam, Nleg, s.copy(), N.copy(), it, np.linalg.norm(F) / max(np.linalg.norm(rhs), 1e-30)))
    return out
def lam_at(out, Nf):
    for a, b in zip(out[:-1], out[1:]):
        if a[1] < Nf <= b[1]: return a[0] + (b[0] - a[0]) * (Nf - a[1]) / (b[1] - a[1])
    return np.nan
