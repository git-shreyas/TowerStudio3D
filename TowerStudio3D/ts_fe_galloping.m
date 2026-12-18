function R = ts_fe_galloping(P, opt)
%TS_FE_GALLOPING  Galloping of iced wires on an FE line section (ts_fe_line), with the towers as Craig-Bampton
%   superelements.
%   1) The line is built with the galloping ice (P.gal.ice) and wind direction (P.gal.dir), as ts_galloping does,
%      and its FE model (ts_fe_line, tower options opt.fe) is brought to the gravity state with full nonlinearity
%      (ts_fe_line_gravity: wire sag and tension, tower deformation, bolt slip).
%   2) Each tower is reduced at its gravity-state tangent (elements, bolt connectors, geometric stiffness) to a
%      Craig-Bampton superelement: the translations of the joints where wires or insulators attach (static
%      constraint modes: exact static condensation) plus opt.nmode fixed-interface modes. The wires and
%      insulators stay exact, tension-only, large-displacement trusses.
%   3) The reduced system is integrated in time (HHT-alpha, opt.alpha = 0: average acceleration as ts_dynamic;
%      Newton, sub-steps if a step does not converge) under gravity (held), the quasi-steady aerodynamic forces of
%      ts_aero on the wires selected by P.gal.apply (steady wind + turbulence, ramped in) and the drag of the tower
%      members scaled by (U(t)/Vref)^2, as in ts_galloping. Damping as ts_line_damping: Rayleigh ratio P.dyn.xi at
%      the first two frequencies of one tower on the towers, mass-proportional ratio P.line.xi_c at the
%      fundamental frequency of the wires.
%   4) Member forces of the middle tower are recovered in every FE element from the superelement coordinates
%      (linear about the gravity state), every opt.dtrec seconds.
%   The towers respond linearly about their gravity state: bolt slip and yielding during the galloping run are
%   not followed (ts_galloping, the bar model, keeps bolt slip). Check R.cb.err (accuracy of the reduction).
%   opt: fe (struct for ts_fe_tower, default struct('imp',0)), nmode (20), alpha (0), dtrec (0.02 s), nframes (400),
%        progress (function handle progress(fraction)), maxit (25), tol (1e-8)
%   R: m (bar line model), fe, G (FE gravity state), t, wire (per wire: mid-span displacement history uz, ux, uy
%      [m] relative to the gravity state, mid-span tension T [N], tension at the middle tower Ttow), trec,
%      top (middle-tower top displacement history, 3 x nrec), mem (middle tower: N (pieces x nrec) mean axial force,
%      env (worst elastic utilisation |N|/Npl + |My|/Mely + |Mz|/Melz over time, per piece), Nmax, Nmin),
%      cb (reduction data: T, ik, bk, nmode, fw (fixed-interface frequencies), err), y (reduced coordinates at the
%      animation frames, tf), expand (function: frame index -> FE displacement vector), ok, msg, time.
if nargin < 2, opt = struct(); end
o = struct('fe', struct('imp',0), 'nmode', 20, 'alpha', 0, 'dtrec', 0.02, 'nframes', 400, 'progress', [], ...
           'maxit', 25, 'tol', 1e-8);
fl = fieldnames(opt);  for i = 1:numel(fl), o.(fl{i}) = opt.(fl{i}); end
t0 = tic;
gal = P.gal;  P.line.ice = gal.ice;  P.wind.dir = gal.dir;  P.line.on = 1;
m = ts_line(P);
fe = ts_fe_line(m, o.fe);
G = ts_fe_line_gravity(fe);
if ~G.ok || abs(G.lam(end) - 1) > 1e-9, error('ts_fe_galloping:gravity','Gravity state of the FE line did not converge: %s', G.msg); end
SG = G.S;  nT = m.ntow;  nd = fe.ndof;  nm = o.nmode;
% ---------------- towers: nodes, boundary DOFs (wire / insulator attachments), tangent at the gravity state
ntw = zeros(fe.nn,1);
for k = 1:numel(fe.mem), ntw(fe.mem(k).nodes) = fe.tow(k); end
for k = 1:nT, ntw((k-1)*fe.nja1 + (1:fe.nja1)) = k; end
dtw = ntw(fe.dofnode);
trn = unique([fe.tr.n1; fe.tr.n2]);  bn = trn(ntw(trn) > 0);
isb = false(nd,1);  db = fe.dof(bn,1:3);  isb(db(db > 0)) = true;
fet = fe;  fet.tr = [];
[ft, Kt, ~, oG] = ts_fe_asm(fet, SG);  Kt = 0.5*(Kt + Kt.');
% ---------------- Craig-Bampton reduction of every tower
cb = struct('ik', {}, 'bk', {}, 'T', {}, 'Kr', {}, 'Mr', {}, 'fr', {}, 'fw', {});
for k = 1:nT
    ik = find(dtw == k);  bk = ik(isb(ik));  ii = ik(~isb(ik));
    Kii = Kt(ii,ii);  Mi = fe.M(ii);
    Psi = -(Kii \ full(Kt(ii,bk)));
    [Phi, w2] = cbmodes(Kii, Mi, nm);
    [~, pb] = ismember(bk, ik);  [~, pii] = ismember(ii, ik);
    T = zeros(numel(ik), numel(bk) + nm);
    T(pb, 1:numel(bk)) = eye(numel(bk));  T(pii,:) = [Psi Phi];
    Kk = Kt(ik,ik);  Mk = fe.M(ik);
    Kr = T.'*(Kk*T);  Kr = 0.5*(Kr + Kr.');  Mr = T.'*(Mk.*T);  Mr = 0.5*(Mr + Mr.');
    cb(k) = struct('ik', ik, 'bk', bk, 'T', T, 'Kr', Kr, 'Mr', Mr, 'fr', T.'*ft(ik), 'fw', sqrt(max(w2,0))/(2*pi));
end
% ---------------- reduced coordinates y = [wire DOFs; boundary DOFs; modal coordinates of every tower]
wd = fe.wdof(:);  bd = find(isb);  nw = numel(wd);  nb = numel(bd);  nr = nw + nb + nT*nm;
rid = zeros(nd,1);  rid(wd) = 1:nw;  rid(bd) = nw + (1:nb);
Mred = sparse(wd*0 + (1:nw).', (1:nw).', fe.M(wd), nr, nr);  Kt_r = sparse(nr,nr);  fGt = zeros(nr,1);
rk = cell(nT,1);
for k = 1:nT
    rk{k} = [rid(cb(k).bk); nw + nb + (k-1)*nm + (1:nm).'];
    Mred(rk{k},rk{k}) = Mred(rk{k},rk{k}) + cb(k).Mr;
    Kt_r(rk{k},rk{k}) = Kt_r(rk{k},rk{k}) + cb(k).Kr;
    fGt(rk{k}) = fGt(rk{k}) + cb(k).fr;
end
% accuracy of the reduction: static response of the middle tower to a unit force pattern on its boundary, and the
% first tower frequencies (boundary free) against the full tower model
km = m.mtower;  c1 = cb(km);
Kk = Kt(c1.ik,c1.ik);  fb = ones(numel(c1.bk),1);  [~, pb] = ismember(c1.bk, c1.ik);
pf = zeros(numel(c1.ik),1);  pf(pb) = fb;  uf = Kk \ pf;  ur = c1.T*(c1.Kr \ (c1.T.'*pf));
err_static = norm(ur - uf)/norm(uf);
[~, Dk] = eig(c1.Kr, c1.Mr);  ftr = sort(sqrt(max(real(diag(Dk)),0)))/(2*pi);
fet1 = fet;  Mo = modal_sub(Kk, fe.M(c1.ik), 3);
cbinfo = struct('nmode', nm, 'fw', c1.fw, 'f_red', ftr(1:3), 'f_full', Mo, 'err_static', err_static, ...
                'err_f', max(abs(ftr(1:3) - Mo)./Mo), 'nr', nr, 'nb', nb, 'nw', nw);
% ---------------- trusses in reduced coordinates
tr = fe.tr;  ntr = numel(tr.n1);
XG = fe.X0 + SG.U;
r1 = reshape(rid(max(fe.dof(tr.n1,1:3),1)).*(fe.dof(tr.n1,1:3) > 0), ntr, 3).';
r2 = reshape(rid(max(fe.dof(tr.n2,1:3),1)).*(fe.dof(tr.n2,1:3) > 0), ntr, 3).';
TR = struct('r1', r1, 'r2', r2, 'X1', XG(tr.n1,:).', 'X2', XG(tr.n2,:).', 'k', (tr.EA(:)./tr.L0(:)).', 'L0', tr.L0(:).', 'nr', nr);
[ftr0, Ktr0] = trussFK(zeros(nr,1), TR);
% ---------------- loads, aerodynamics, damping
dt = gal.dt;  ns = round(gal.dur/dt);  t = (0:ns)*dt;
A = ts_aero_setup(m, gal, t);
L = ts_loads(m);  hist = (A.Ug/max(P.wind.Vref,eps)).^2;
pwt = ts_fe_map(fe, m, L.pwt);  pwr = zeros(nr,1);  pwr(1:nw) = pwt(wd);
for k = 1:nT, pwr(rk{k}) = pwr(rk{k}) + cb(k).T.'*pwt(cb(k).ik); end
pc = ftr0 + fGt;                                            % gravity held: y = 0 is the equilibrium
jb = unique(m.idx(A.bars,:));  jb = jb(jb > 1) - 1;          % bar-model DOFs the aerodynamic bars touch
fb = fe.bmap(m.dofnode(jb));  fq = m.dofq(jb);  fdj = fe.dof(sub2ind(size(fe.dof), fb, fq));
ra = rid(fdj);  if any(ra == 0), error('ts_fe_galloping:aero','An aerodynamic wire node is not in the reduced model.'); end
uga = SG.U(sub2ind(size(SG.U), fb, fq));
aero = @(y, v, tt) aerored(y, v, tt, m, A, jb, ra, uga, nr);
[f1, f2] = deal(0);  [Vt, Dt] = eig(c1.Kr, c1.Mr);  ft2 = sort(sqrt(max(real(diag(Dt)),0)))/(2*pi);  f1 = ft2(1);  f2 = ft2(2);
xi = P.dyn.xi;  w1 = 2*pi*f1;  w2 = 2*pi*f2;  a0 = 2*xi*w1*w2/(w1 + w2);  a1 = 2*xi/(w1 + w2);
fc = Inf;
for r = 1:numel(m.wires)
    W = m.wires(r);  e = W.bars(1);  mu = m.M(m.dofmap(m.conn(e,2),1))/m.L0(e);
    fc = min(fc, sqrt(W.H/max(mu,eps))/(2*m.span));
end
cm = 2*P.line.xi_c*2*pi*fc;
C = sparse(1:nw, 1:nw, cm*fe.M(wd), nr, nr) + a1*Ktr0;
for k = 1:nT, C(rk{k},rk{k}) = C(rk{k},rk{k}) + a0*cb(k).Mr + a1*cb(k).Kr; end
% ---------------- records: wires at mid-span of the reported span and at the middle tower, top of the middle tower
sp = m.mspan;  nwr = numel(m.wires);  bar2tr = zeros(m.nb,1);  bar2tr(tr.bar) = 1:ntr;
wm = zeros(nwr,3);  wtm = zeros(nwr,1);  wtt = zeros(nwr,1);
for r = 1:nwr
    W = m.wires(r);  nmid = W.mid(sp);  d3 = fe.dof(fe.bmap(nmid),1:3);  wm(r,:) = rid(d3);
    b = W.sbars{sp};  wtm(r) = bar2tr(b(round(end/2)));
    if W.ins(km) > 0, wtt(r) = bar2tr(W.ins(km)); else, bt = W.sbars{max(1,sp-1)}; wtt(r) = bar2tr(bt(end)); end
end
tn = fe.bmap((km-1)*m.nn1 + m.tower.topnode);  [~, ptop] = ismember(fe.dof(tn,1:3), c1.ik);
Ttop = c1.T(ptop,:);
% member forces of the middle tower: element local forces linear in its superelement coordinates
e1 = find(fe.tow(fe.el.mem) == km);  e1 = e1(:).';  ne1 = numel(e1);  nq = size(c1.T,2);
Bk = oG.B(:,:,e1);  Kl = oG.Kl(:,:,e1);  flG = oG.fl(:,e1);
ed = fe.edof(:,e1);  loc = zeros(nd,1);  loc(c1.ik) = 1:numel(c1.ik);
Fs = zeros(7*ne1, nq);
for j = 1:nq
    da = zeros(nd,1);  da(c1.ik) = c1.T(:,j);
    de = zeros(12,ne1);  msk = ed > 0;  de(msk) = da(ed(msk));
    pl = sum(Bk.*reshape(de,1,12,ne1), 2);  flj = sum(Kl.*reshape(pl,1,7,ne1), 2);
    Fs(:,j) = reshape(flj, [], 1);
end
pcs = find(fe.tow == km);  np1 = numel(pcs);  emem = fe.el.mem(e1);
[~, pe] = ismember(emem, pcs);
yfa = fe.el.yf(:,e1);  zfa = fe.el.zf(:,e1);  afa = fe.el.af(:,e1);
Ae = sum(afa,1);  Wz = sum(afa.*yfa.^2,1)./max(abs(yfa),[],1);  Wy = sum(afa.*zfa.^2,1)./max(abs(zfa),[],1);
fy = fe.el.fy(e1);
% ---------------- time integration (HHT-alpha, Newton)
al = o.alpha;  be = (1 - al)^2/4;  ga = 0.5 - al;
rs = max(1, round(o.dtrec/dt));  nrec = floor(ns/rs) + 1;  fs = max(1, ceil(ns/o.nframes));  nfr = floor(ns/fs) + 1;
trec = (0:nrec-1)*rs*dt;
Uw = zeros(nwr,3,nrec);  Tm = zeros(nwr,nrec);  Tt = zeros(nwr,nrec);  Utop = zeros(3,nrec);
Nm = zeros(np1,nrec);  env = zeros(np1,1);
Y = zeros(nr,nfr);  tf = (0:nfr-1)*fs*dt;
y = zeros(nr,1);  v = zeros(nr,1);
F = @(k, y, v) pc + hist(k)*pwr + aero(y, v, t(k));
[fi, ~, Tn] = trussFK(y, TR);  fi = fi + fGt;
Fn = F(1, y, v);  acc = Mred \ (Fn - fi - C*v);
ok = true;  msg = 'completed';  ir = 1;  ifr = 1;
record(1, y);
for k = 2:ns+1
    [conv, y1, v1, a1n, f1n, Fk] = hstep(y, v, acc, fi, Fn, k, dt);
    if ~conv                                              % sub-steps
        for nsb = [2 4 8]
            ys = y;  vs = v;  as = acc;  fs_ = fi;  Fs_ = Fn;  conv = true;
            for j = 1:nsb
                [conv, ys, vs, as, fs_, Fs_] = hstep(ys, vs, as, fs_, Fs_, k, dt/nsb, (k - 2 + j/nsb)*dt);
                if ~conv, break; end
            end
            if conv, y1 = ys;  v1 = vs;  a1n = as;  f1n = fs_;  Fk = Fs_;  break; end
        end
    end
    if ~conv, ok = false;  msg = sprintf('no convergence at t = %.3f s', t(k));  break; end
    y = y1;  v = v1;  acc = a1n;  fi = f1n;  Fn = Fk;
    if mod(k-1, rs) == 0, ir = ir + 1;  record(ir, y); end
    if mod(k-1, fs) == 0, ifr = ifr + 1;  Y(:,ifr) = y; end
    if ~isempty(o.progress) && mod(k, 200) == 0, o.progress(k/(ns+1)); end
end
nrec = ir;  nfr = ifr;
wire = struct('name', {m.wires.name}, 'uz', [], 'ux', [], 'uy', [], 'T', [], 'Ttow', []);
for r = 1:nwr
    wire(r).ux = squeeze(Uw(r,1,1:nrec)).';  wire(r).uy = squeeze(Uw(r,2,1:nrec)).';  wire(r).uz = squeeze(Uw(r,3,1:nrec)).';
    wire(r).T = Tm(r,1:nrec);  wire(r).Ttow = Tt(r,1:nrec);
end
Nmv = Nm(:,1:nrec);
mem = struct('pieces', pcs, 'N', Nmv, 'Nmax', max(Nmv,[],2), 'Nmin', min(Nmv,[],2), 'env', env);
cbinfo.T = {cb.T};  cbinfo.ik = {cb.ik};  cbinfo.bk = {cb.bk};  cbinfo.rk = rk;  cbinfo.rid = rid;
R = struct('m', m, 'fe', fe, 'G', G, 't', t, 'trec', trec(1:nrec), 'wire', wire, 'top', Utop(:,1:nrec), 'mem', mem, ...
           'cb', cbinfo, 'y', Y(:,1:nfr), 'tf', tf(1:nfr), 'ok', ok, 'msg', msg, 'damping', [a0 a1 cm], ...
           'ftower', [f1 f2], 'P', P, 'time', toc(t0));
R.expand = @(i) expandframe(R, i);

    function record(i, yy)
        for rr = 1:nwr
            w3 = wm(rr,:);  u3 = zeros(1,3);  u3(w3 > 0) = yy(w3(w3 > 0));  Uw(rr,:,i) = u3;
        end
        Tm(:,i) = Tn(wtm);  Tt(:,i) = Tn(wtt);
        qk = yy(rk{km});  Utop(:,i) = Ttop*qk;
        fle = flG + reshape(Fs*qk, 7, ne1);
        Ne = fle(1,:);  M1 = max(abs([fle(3,:); fle(6,:)]),[],1);  M2 = max(abs([fle(4,:); fle(7,:)]),[],1);
        ut = abs(Ne)./(Ae.*fy) + M1./(Wy.*fy) + M2./(Wz.*fy);
        Nm(:,i) = accumarray(pe(:), Ne(:), [np1 1])./accumarray(pe(:), 1, [np1 1]);
        env = max(env, accumarray(pe(:), ut(:), [np1 1], @max));
    end

    function [conv, yn, vn, an, fn, Fk] = hstep(y0, v0, a0_, f0, F0, k, h, tk)
        if nargin < 8, tk = t(k); end
        if h == dt, hk = hist(k); else, hk = interp1(t, hist, tk); end
        Dl = h*v0 + h^2*(0.5 - be)*a0_;  yn = y0 + Dl;  conv = false;
        for it = 1:o.maxit
            an = (yn - y0 - h*v0 - h^2*(0.5 - be)*a0_)/(be*h^2);
            vn = v0 + h*((1 - ga)*a0_ + ga*an);
            [ftn, Ktn, Tn] = trussFK(yn, TR);  fn = ftn + fGt + Kt_r*yn;
            Fk = pc + hk*pwr + aero(yn, vn, tk);
            r = (1 + al)*Fk - al*F0 - Mred*an - (1 + al)*(C*vn + fn) + al*(C*v0 + f0);
            sc = max([norm(Fk), norm(Mred*an), norm(fn), 1]);
            if norm(r) <= o.tol*sc, conv = true; break; end
            Ke = Mred/(be*h^2) + (1 + al)*(ga/(be*h)*C + Ktn + Kt_r);
            dy = Ke \ r;
            if ~all(isfinite(dy)), break; end
            yn = yn + dy;
        end
    end
end

% =====================================================================================================================
function [Phi, w2] = cbmodes(K, Mv, nm)
% lowest nm modes of (K, diag(Mv)), mass-normalised
n = numel(Mv);  Di = spdiags(1./sqrt(Mv(:)), 0, n, n);  A = Di*K*Di;  A = 0.5*(A + A.');
if exist('OCTAVE_VERSION','builtin') > 0, sig = 'sm'; else, sig = 'smallestabs'; end
[V, D] = eigs(A, nm, sig);  [w2, o] = sort(real(diag(D)));  V = V(:,o);
Phi = Di*V;
end

function f = modal_sub(K, Mv, nm)
[~, w2] = cbmodes(K, Mv, nm);  f = sqrt(max(w2,0))/(2*pi);
end

function [f, K, N] = trussFK(y, TR)
% internal forces, tangent and axial forces of the trusses (wires, insulators) at reduced coordinates y
yz = [0; y];
u1 = yz(TR.r1 + 1);  u2 = yz(TR.r2 + 1);
v = (TR.X2 + u2) - (TR.X1 + u1);  l = sqrt(sum(v.^2,1));  e = v./l;
dl = l - TR.L0;  ten = dl > 0;  sl = ten + 1e-6*~ten;
N = (TR.k.*dl.*sl).';  kN = TR.k.*sl;
g = N.'.*e;  nr = TR.nr;  nt = numel(l);
ok1 = TR.r1 > 0;  ok2 = TR.r2 > 0;
f = accumarray(TR.r2(ok2), g(ok2), [nr 1]) - accumarray(TR.r1(ok1), g(ok1), [nr 1]);
if nargout > 1
    ee = reshape(e,3,1,nt).*reshape(e,1,3,nt);
    Kt = reshape(kN,1,1,nt).*ee + reshape(N.'./l,1,1,nt).*(repmat(eye(3),1,1,nt) - ee);
    I1 = reshape(repmat(reshape(TR.r1,3,1,nt),1,3,1),[],1);  J1 = reshape(repmat(reshape(TR.r1,1,3,nt),3,1,1),[],1);
    I2 = reshape(repmat(reshape(TR.r2,3,1,nt),1,3,1),[],1);  J2 = reshape(repmat(reshape(TR.r2,1,3,nt),3,1,1),[],1);
    rr = [I1; I1; I2; I2];  cc = [J1; J2; J1; J2];  vv = [Kt(:); -Kt(:); -Kt(:); Kt(:)];
    ok = rr > 0 & cc > 0;
    K = sparse(rr(ok), cc(ok), vv(ok), nr, nr);
end
end

function fr = aerored(y, v, tt, m, A, jb, ra, uga, nr)
% quasi-steady wire forces of ts_aero, evaluated on the bar-model DOFs the aerodynamic bars touch
ub = zeros(m.ndof,1);  vb = ub;
ub(jb) = uga + y(ra);  vb(jb) = v(ra);
fb = ts_aero(ub, vb, tt, m, A);
fr = accumarray(ra, fb(jb), [nr 1]);
end

function a = expandframe(R, i)
% FE displacement vector (from the undeformed geometry) at animation frame i
fe = R.fe;  y = R.y(:,i);  cb = R.cb;
a = ts_fe_dofvec(fe, R.G.S);
a(fe.wdof) = a(fe.wdof) + y(cb.rid(fe.wdof));
for k = 1:numel(cb.T), a(cb.ik{k}) = a(cb.ik{k}) + cb.T{k}*y(cb.rk{k}); end
end
