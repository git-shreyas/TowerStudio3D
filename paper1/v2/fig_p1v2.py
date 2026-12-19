"""Figures of paper 1, v2 (Results in Engineering), from the saved study cases (paper1/out/caseNN.mat) and the
fine-step bar-model runs of p1v2_bar_fine.m (barfineNN.mat).
Run:  python -I fig_p1v2.py [<repo> <figdir> [names]]  (defaults: ../.. and figures)
Every plotted number comes from those files."""
import os, sys
import numpy as np
import scipy.io as sio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from matplotlib.collections import LineCollection

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', '..'), 'paper1', 'out')
FIG = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'figures')
os.makedirs(FIG, exist_ok=True)

# fixed categorical order (validated reference palette, light mode), plus neutral inks
C1, C2, C3, C4, C5 = '#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac'
INK, GREY, LGREY = '#222222', '#7a7a7a', '#c8c8c8'
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['DejaVu Serif'], 'font.size': 8, 'axes.labelsize': 8,
                     'axes.titlesize': 8, 'legend.fontsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'lines.linewidth': 1.2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42, 'savefig.dpi': 300})
MM = 1 / 25.4
W2, W1 = 140 * MM, 90 * MM   # page text width of the manuscript is 137 mm


def load(ic):
    f = os.path.join(OUT, 'case%02d.mat' % ic)
    if not os.path.exists(f):
        return None
    return sio.loadmat(f, squeeze_me=True, struct_as_record=False)['S']


class _Bar:
    pass


def loadbar(ic):
    f = os.path.join(HERE, 'out', 'barfine%02d.mat' % ic)
    if not os.path.exists(f):
        return None
    S = sio.loadmat(f, squeeze_me=True, struct_as_record=False)['S']
    B = _Bar(); B.u = np.asarray(S.uapex, float); B.lam = np.asarray(S.lam, float)
    return B


def dyns(S):
    d = getattr(S, 'dyn', [])
    if isinstance(d, np.ndarray):
        return list(d.ravel())
    if d is None or (hasattr(d, 'size') and d.size == 0):
        return []
    return [d]


def panel_label(ax, s, x=-0.14, y=1.02, threed=False):
    if threed:
        ax.text2D(0.0, 1.0, s, transform=ax.transAxes, fontweight='bold', va='bottom')
    else:
        ax.text(x, y, s, transform=ax.transAxes, fontweight='bold', va='bottom')


def segs(S, U=None, scale=1.0, which=None):
    """line segments of every member piece (through its nodes); U: nodal displacements (nn x 3)"""
    X = np.asarray(S.X0, float)
    if U is not None:
        X = X + scale * np.asarray(U, float)
    out, idx = [], []
    for k, nd in enumerate(S.memnodes):
        nd = np.atleast_1d(np.asarray(nd, int)) - 1
        if which is not None and not which(k):
            continue
        P = X[nd]
        for a in range(len(nd) - 1):
            out.append([P[a], P[a + 1]])
            idx.append(k)
    return np.array(out), np.array(idx)


def proj(P, elev, azim):
    """orthographic view of points P (..., 3) from elevation/azimuth in degrees (matplotlib convention), as 2D"""
    e, a = np.radians(elev), np.radians(azim)
    r = np.array([-np.sin(a), np.cos(a), 0.0]); u = np.array([-np.sin(e) * np.cos(a), -np.sin(e) * np.sin(a), np.cos(e)])
    P = np.asarray(P, float)
    return np.stack([P @ r, P @ u], axis=-1)


# ------------------------------------------------------------------------------------------- Fig 1: model + joint law
def fig_model():
    S = load(13) or load(1)
    if S is None:
        return
    grp = np.asarray(S.grp, int)
    orig = np.asarray(S.orig, int)
    fig = plt.figure(figsize=(W2, 104 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.0, 1.0])
    ax = fig.add_subplot(gs[0, 0])
    EL, AZ = 12, -60
    sty = {1: (INK, 1.1, 'legs'), 2: (C1, 0.7, 'horizontals'), 3: (C2, 0.7, 'diagonals'), 4: (C3, 0.7, 'plan bracing'),
           5: (C4, 0.8, 'cross-arms')}
    sg, _ = segs(S, which=lambda k: orig[k] == 0)
    ax.add_collection(LineCollection(proj(sg, EL, AZ), colors=GREY, linewidths=0.35))
    for g, (c, lw, lab) in sty.items():
        sg, _ = segs(S, which=lambda k: grp[k] == g and orig[k] > 0)
        if len(sg):
            ax.add_collection(LineCollection(proj(sg, EL, AZ), colors=c, linewidths=lw))
    X = np.asarray(S.X0)
    Q = proj(X, EL, AZ); ax.set_xlim(Q[:, 0].min() - 1.8, Q[:, 0].max() + 0.3); ax.set_ylim(Q[:, 1].min() - 0.5, Q[:, 1].max() + 0.6)
    ax.set_aspect('equal'); ax.set_axis_off()
    xs = Q[:, 0].min() - 1.2                                         # height scale, projected at the tower axis
    for z in (0, 10, 20, 30):
        y = proj(np.array([0.0, 0.0, z]), EL, AZ)[1]
        ax.plot([xs, xs + 0.3], [y, y], color=INK, lw=0.6); ax.text(xs - 0.2, y, '%d' % z, ha='right', va='center', fontsize=7)
    ax.plot([xs, xs], [proj(np.zeros(3), EL, AZ)[1], proj(np.array([0, 0, 30.0]), EL, AZ)[1]], color=INK, lw=0.6)
    ax.text(xs - 0.2, proj(np.array([0, 0, 33.0]), EL, AZ)[1], 'z (m)', ha='right', va='center', fontsize=7)
    from matplotlib.lines import Line2D
    hd = [Line2D([], [], color=c, lw=max(lw, 1.0)) for g, (c, lw, lab) in sty.items()] + [Line2D([], [], color=GREY, lw=1.0)]
    ax.legend(hd, [lab for g, (c, lw, lab) in sty.items()] + ['redundants'], loc='upper left', bbox_to_anchor=(0.0, 0.0),
              frameon=False, handlelength=1.2, ncol=2, columnspacing=0.6, fontsize=6.5)
    ax.set_title('(a) tower', loc='left')
    # (b) mesh detail: one face of panel 4 (12-16.5 m), elements within 0.12 m of the face plane, projected
    ax2 = fig.add_subplot(gs[0, 1])
    n1 = np.asarray(S.n1, int) - 1; n2 = np.asarray(S.n2, int) - 1
    nj = int(S.nj)
    legj = []
    for k in np.where((grp == 1) & (orig > 0))[0]:
        nd = np.atleast_1d(np.asarray(S.memnodes[k], int)) - 1
        legj += [nd[0], nd[-1]]
    legj = np.unique(legj); legj = legj[legj < nj]
    o = np.argsort(X[legj, 2]); zz = X[legj, 2][o]; hh = np.abs(X[legj, 1])[o]
    yface = lambda z: -np.interp(z, zz, hh)
    z0, z1 = 11.9, 16.6
    near = (np.abs(X[:, 1] - yface(X[:, 2])) < 0.12) & (X[:, 2] > z0) & (X[:, 2] < z1)
    sel = near[n1] & near[n2]
    Lc = np.stack([X[n1[sel]][:, [0, 2]], X[n2[sel]][:, [0, 2]]], axis=1)
    ax2.add_collection(LineCollection(Lc, colors=INK, linewidths=0.6))
    nd = np.unique(np.r_[n1[sel], n2[sel]])
    ax2.plot(X[nd, 0], X[nd, 2], '.', ms=2.0, color=C1)
    jn = nd[nd < nj]
    ax2.plot(X[jn, 0], X[jn, 2], 'o', ms=3.5, mfc='none', mec=C2, mew=0.8)
    if hasattr(S, 'cn_J'):
        J = np.unique(np.asarray(S.cn_J, int) - 1)
        Jf = J[near[J]]
        ax2.plot(X[Jf, 0], X[Jf, 2], 's', ms=5, mfc='none', mec=C3, mew=0.8)
    ax2.set_aspect('equal'); ax2.set_xlabel('x (m)'); ax2.set_ylabel('z (m)')
    ax2.set_title('(b) panel 4, one face', loc='left')
    ax2.plot([], [], '.', ms=4, color=C1, label='element nodes')
    ax2.plot([], [], 'o', ms=4, mfc='none', mec=C2, label='joints')
    ax2.plot([], [], 's', ms=4, mfc='none', mec=C3, label='bolted ends (connectors)')
    ax2.legend(loc='upper center', bbox_to_anchor=(0.5, -0.2), frameon=False, ncol=1)
    # (c) joint law
    ax3 = fig.add_subplot(gs[0, 2])
    E = sio.loadmat([f for f in (os.path.join(HERE, 'out_extra', 'extra.mat'), os.path.join(HERE, '..', 'out_extra', 'extra.mat')) if os.path.exists(f)][0], squeeze_me=True, struct_as_record=False)
    JL = E['JL']
    ax3.plot(1e3 * np.asarray(JL.d), 1e-3 * np.asarray(JL.N), color=C1, lw=1.0)
    q = JL.q
    ax3.axhline(1e-3 * q.Fy, color=GREY, lw=0.5, ls=':'); ax3.axhline(-1e-3 * q.Fy, color=GREY, lw=0.5, ls=':')
    ax3.axvline(1e3 * q.gap, color=GREY, lw=0.5, ls='--'); ax3.axvline(-1e3 * q.gap, color=GREY, lw=0.5, ls='--')
    ax3.set_xlim(-1.6, 1.6); ax3.set_ylim(-40, 40)
    ax3.text(1e3 * q.gap + 0.05, -36, 'bearing', color=GREY, fontsize=6.5)
    ax3.text(-1.55, 1e-3 * q.Fy + 1.5, r'$F_s$', color=GREY, fontsize=7)
    ax3.set_xlabel('slip $d$ (mm)'); ax3.set_ylabel('connector force $N$ (kN)')
    ax3.set_title('(c) bolt-group law', loc='left')
    fig.subplots_adjust(left=0.02, right=0.98, wspace=0.5, bottom=0.16, top=0.94)
    fig.savefig(os.path.join(FIG, 'fig_model.pdf')); fig.savefig(os.path.join(os.environ.get('PNGDIR', FIG), 'fig_model.png'), dpi=110)
    plt.close(fig)


# ------------------------------------------------------------------------------------------- Fig 2: push-over paths
def curve(ax, S, c, lab, ls='-', bar=False):
    u = 1e3 * np.asarray(S.u, float); lam = np.asarray(S.lam, float)
    ax.plot(u, lam, ls, color=c, lw=1.1, label=lab)
    if bar:
        return
    for d in dyns(S):
        x = 1e3 * float(d.u0)
        if str(d.outcome).startswith('ran away'):
            ax.plot(x, d.lam, 'x', color=c, ms=6, mew=1.3)
        elif str(d.outcome).startswith('settled'):
            ax.plot(x, d.lam, 'o', color=c, ms=5, mfc='white', mew=1.1)


def fig_paths():
    cs = {k: load(k) for k in (1, 13, 14, 12, 15)}
    cs[16] = loadbar(16); cs[26] = loadbar(26)
    fig = plt.figure(figsize=(W2, 135 * MM)); gs = fig.add_gridspec(2, 2)
    axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    ax = axs[0]
    if cs[1] is not None: curve(ax, cs[1], C1, 'rigid joints')
    if cs[14] is not None: curve(ax, cs[14], C3, 'slip at one end')
    if cs[13] is not None: curve(ax, cs[13], C2, 'slip at both ends')
    if cs[26] is not None: curve(ax, cs[26], GREY, 'bar model, rigid', ls=':', bar=True)
    if cs[16] is not None: curve(ax, cs[16], INK, 'bar model, slip', ls='--', bar=True)
    ax.set_xlabel('apex displacement along the wind (mm)', fontsize=7.5); ax.set_ylabel(r'load factor on the wind $\lambda$')
    ax.set_title('(a) LC2, wind normal to the line', loc='left')
    ax.set_xlim(0, 700); ax.set_ylim(0, 9)
    ax.legend(loc='lower right', frameon=False, fontsize=6.5)
    ax = axs[1]
    if cs[12] is not None: curve(ax, cs[12], C1, 'FE, rigid joints')
    if cs[15] is not None: curve(ax, cs[15], C2, 'FE, slip at both ends')
    ax.set_xlabel('top displacement along the load (mm)'); ax.set_ylabel(r'load factor $\lambda$')
    ax.set_title('(b) LC3, wind + broken conductor', loc='left')
    ax.set_xlim(left=0); ax.set_ylim(0, 7)
    ax.plot([], [], 'o', color=INK, mfc='white', ms=5, label='check settled')
    ax.plot([], [], 'x', color=INK, ms=6, label='check ran away')
    ax.legend(loc='upper left', frameon=False)
    ax = axs[2]
    S = cs[15]
    if S is not None:
        for d, c in zip(dyns(S), [C3, C2, C4, C5]):
            t = np.asarray(d.t, float); du = 1e3 * np.asarray(d.du, float)
            ax.plot(t, du, color=c, lw=1.0, label=r'$\lambda$ = %.3f, %s' % (d.lam, str(d.outcome).split(':')[0]))
        ax.set_yscale('symlog', linthresh=10)
    ax.set_xlabel('time at constant load (s)'); ax.set_ylabel('displacement from the peak (mm)')
    ax.set_title('(c) dynamic checks, LC3 with slip', loc='left')
    ax.legend(loc='upper left', frameon=False)
    fig.tight_layout(w_pad=2.0, h_pad=1.5)
    fig.savefig(os.path.join(FIG, 'fig_paths.pdf')); fig.savefig(os.path.join(os.environ.get('PNGDIR', FIG), 'fig_paths.png'), dpi=110)
    plt.close(fig)


# ------------------------------------------------------------------------------------------- Fig 3: collapse shapes
def fig_shapes():
    cases = [(1, 'rigid joints'), (14, 'slip at one end'), (13, 'slip at both ends')]
    fig = plt.figure(figsize=(W2, 170 * MM))
    vmax = 10.0
    cmap = plt.get_cmap('Blues')
    GS = fig.add_gridspec(2, 3, height_ratios=[1.55, 1.0])
    for i, (ic, lab) in enumerate(cases):
        S = load(ic)
        if S is None:
            continue
        bowr = 1e3 * np.asarray(S.mem.bow, float) / np.asarray(S.Lmem, float)   # additional bow / L (per mille)
        fail = np.atleast_1d(np.asarray(S.fail, int)) - 1
        g = fail[0]
        X0 = np.asarray(S.X0, float)
        gn = np.atleast_1d(np.asarray(S.memnodes[g], int)) - 1
        cg = X0[gn].mean(axis=0)
        for row, (sc, lim) in enumerate([(5.0, None), (10.0, 1.9)]):
            ax = fig.add_subplot(GS[row, i])
            EL, AZ = 8, -35
            if lim is None:
                which = None
            else:
                which = lambda kk: np.all(np.abs(X0[np.atleast_1d(np.asarray(S.memnodes[kk], int)) - 1] - cg) <= lim + 0.6, axis=1).any()
            sg, k = segs(S, U=S.Upeak, scale=sc, which=which)
            val = np.clip(bowr[k], 0, vmax) / vmax
            ax.add_collection(LineCollection(proj(sg, EL, AZ), colors=[cmap(0.25 + 0.75 * v) for v in val], linewidths=0.35 + 1.4 * val))
            sg1, _ = segs(S, U=S.Upeak, scale=sc, which=lambda kk: kk == g)
            ax.add_collection(LineCollection(proj(sg1, EL, AZ), colors=C2, linewidths=2.4))
            if lim is None:
                Q = proj(sg.reshape(-1, 3), EL, AZ)
                ax.set_xlim(Q[:, 0].min() - 0.3, Q[:, 0].max() + 0.3); ax.set_ylim(Q[:, 1].min() - 0.3, Q[:, 1].max() + 0.3)
                ax.set_title('(%s) %s\n' % ('abc'[i], lab) + r'$\lambda_u$ = %.3f' % S.lam_u + '\nmost deformed: %s' % ( S.secname[g].replace('x', r'$\times$'),),
                             fontsize=7.5)
            else:
                c2 = proj(cg, EL, AZ)
                ax.set_xlim(c2[0] - lim, c2[0] + lim); ax.set_ylim(c2[1] - lim, c2[1] + lim)
                ax.set_title('(%s) close-up at %.1f m\ndisplacements $\\times$10' % ('def'[i], cg[2]), fontsize=7.5)
            ax.set_aspect('equal'); ax.set_axis_off()
    sm = plt.cm.ScalarMappable(cmap=matplotlib.colors.LinearSegmentedColormap.from_list('b', [cmap(0.25), cmap(1.0)]),
                               norm=plt.Normalize(0, vmax))
    cax = fig.add_axes([0.30, 0.07, 0.40, 0.016])
    cb = fig.colorbar(sm, cax=cax, orientation='horizontal')
    cb.set_label('member bow added by the load at the peak (per mille of member length)\n'
                 'orange: most deformed member; upper row displacements $\\times$5', fontsize=7)
    fig.subplots_adjust(left=0.02, right=0.98, top=0.89, bottom=0.11, wspace=0.08, hspace=0.2)
    fig.savefig(os.path.join(FIG, 'fig_shapes.pdf')); fig.savefig(os.path.join(os.environ.get('PNGDIR', FIG), 'fig_shapes.png'), dpi=110)
    plt.close(fig)


# ------------------------------------------------------------------------------------------- Fig 4: case summary
CASES = [  # (case, label, block)
    (2, '4 elements / member', 'mesh'), (1, '6 elements (reference)', 'mesh'), (3, '8 elements', 'mesh'),
    (4, '10 elements', 'mesh'),
    (5, 'perfect geometry', 'imperfection'), (8, 'first buckling mode, L/1000', 'imperfection'),
    (7, 'bows L/1000, outwards', 'imperfection'), (6, 'bows L/500, signed', 'imperfection'),
    (9, 'concentric connections', 'detailing'), (10, 'X not bolted at crossing', 'detailing'),
    (11, 'no redundant members', 'detailing'),
    (14, 'slip at one end', 'joints'), (13, 'slip at both ends', 'joints'), (19, 'slip both, perfect geometry', 'joints'),
    (25, 'slip both, no redundants', 'joints'),
    (12, 'LC3, rigid', 'broken conductor'), (15, 'LC3, slip at both ends', 'broken conductor')]


def fig_summary():
    rows = []
    for ic, lab, blk in CASES:
        S = load(ic)
        if S is None:
            continue
        rows.append((lab, blk, float(S.lam_u), float(S.lam_first), float(S.lam_cr), ic))
    if not rows:
        return
    fig, ax = plt.subplots(figsize=(W1 * 1.25, 105 * MM))
    y = np.arange(len(rows))[::-1]
    blkc = {'mesh': C1, 'imperfection': C1, 'detailing': C1, 'joints': C2, 'broken conductor': C3}
    for yy, r in zip(y, rows):
        ax.barh(yy, r[2], height=0.62, color=blkc[r[1]], edgecolor='white', linewidth=0.5)
        if r[3] < r[2] - 1e-3:
            ax.plot(r[3], yy, 'o', ms=4, mfc='white', mec=INK, mew=0.8)
        ax.plot(r[4], yy, '|', ms=9, color=INK, mew=1.2)
        ax.text(r[2] + 0.05, yy, '%.3f' % r[2], va='center', fontsize=6.5)
    ref = [r for r in rows if r[5] == 1]
    if ref:
        ax.axvline(ref[0][2], color=GREY, lw=0.6, ls='--')
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlabel(r'load factor on the variable load')
    ax.set_xlim(0, 9.5)
    ax.barh([], [], color=C1, label=r'$\lambda_u$, rigid joints')
    ax.barh([], [], color=C2, label=r'$\lambda_u$, bolt slip')
    ax.barh([], [], color=C3, label=r'$\lambda_u$, LC3')
    ax.plot([], [], 'o', ms=4, mfc='white', mec=INK, label='first member snap (settled)')
    ax.plot([], [], '|', ms=8, color=INK, mew=1.2, label=r'elastic buckling factor $\lambda_{cr}$')
    ax.legend(loc='upper center', bbox_to_anchor=(0.35, -0.11), ncol=2, frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'fig_summary.pdf')); fig.savefig(os.path.join(os.environ.get('PNGDIR', FIG), 'fig_summary.png'), dpi=110)
    plt.close(fig)


# ------------------------------------------------------------------------------------------- Fig 5: joint parameters
def fig_joint():
    fig = plt.figure(figsize=(W2, 130 * MM)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1])
    axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    rig = load(1)
    ax = axs[0]
    cl = [(20, 0.0), (21, 0.5), (13, 1.0), (22, 1.5)]
    pts = [(c, load(ic)) for ic, c in cl]
    pts = [(c, S) for c, S in pts if S is not None]
    if pts:
        ax.plot([p[0] for p in pts], [p[1].lam_u for p in pts], 'o-', color=C2, ms=4, label='slip at both ends')
    if rig is not None:
        ax.axhline(rig.lam_u, color=C1, lw=0.8, ls='--', label='rigid joints')
    ax.set_xlabel(r'free travel of a connector $\delta_0$ (mm)'); ax.set_ylabel(r'$\lambda_u$'); ax.legend(frameon=False, loc='lower left')
    ax.set_ylim(6.9, 8.0)
    panel_label(ax, '(a)')
    ax = axs[1]
    et = [(13, 0.25), (23, 0.5), (24, 1.0)]
    pts = [(e, load(ic)) for ic, e in et]
    pts = [(e, S) for e, S in pts if S is not None]
    if pts:
        Fs = [1e-3 * float(np.median(S.cn_Fy)) for e, S in pts]
        ax.plot(Fs, [S.lam_u for e, S in pts], 'o-', color=C2, ms=4, label='slip at both ends')
        for f, (e, S) in zip(Fs, pts):
            ax.annotate(r'$\eta$ = %.2g' % e, (f, S.lam_u), textcoords='offset points', xytext=(-8, 7), fontsize=6.5)
    if rig is not None:
        ax.axhline(rig.lam_u, color=C1, lw=0.8, ls='--', label='rigid joints')
    ax.set_xlabel('slip load of a bolt group $F_s$ (kN)'); ax.set_ylabel(r'$\lambda_u$'); ax.set_ylim(6.9, 8.0); ax.set_xlim(5, 45)
    panel_label(ax, '(b)')
    ax = axs[2]
    S = load(13)
    if S is not None and hasattr(S, 'cn_slip'):
        X = np.asarray(S.X0); J = np.asarray(S.cn_J, int) - 1
        sl = 1e3 * np.abs(np.asarray(S.cn_slip, float))
        mem = np.asarray(S.cn_mem, int)
        # member group of each connector from the bar-model member (pieces carry orig)
        orig = np.asarray(S.orig, int); grp = np.asarray(S.grp, int)
        gmap = {}
        for k in range(len(orig)):
            if orig[k] > 0:
                gmap.setdefault(orig[k], grp[k])
        g = np.array([gmap.get(mm, 0) for mm in mem])
        for gg, c, lab in [(2, C1, 'horizontals'), (3, C2, 'diagonals'), (5, C4, 'cross-arms')]:
            s = g == gg
            if s.any():
                ax.plot(sl[s], X[J[s], 2], 'o', ms=3, color=c, mfc='none', mew=0.8, label=lab)
        ax.axvline(1.0, color=GREY, lw=0.6, ls='--')
        ax.set_xlabel('slip at the collapse peak (mm)'); ax.set_ylabel('height of the joint (m)')
        ax.legend(frameon=False, loc='center', bbox_to_anchor=(0.45, 0.6), ncol=1)
    panel_label(ax, '(c)', x=-0.07)
    fig.tight_layout(w_pad=2.0, h_pad=1.5)
    fig.savefig(os.path.join(FIG, 'fig_joint.pdf')); fig.savefig(os.path.join(os.environ.get('PNGDIR', FIG), 'fig_joint.png'), dpi=110)
    plt.close(fig)


if __name__ == '__main__':
    which = sys.argv[3:] or ['paths', 'shapes', 'joint']
    for w in which:
        globals()['fig_' + w]()
        print('done', w)
