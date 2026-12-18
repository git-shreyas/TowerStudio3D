function out = ts_dynamic(m, u0, st0, pc, pat, hist, dt, opt)
%TS_DYNAMIC  Nonlinear transient analysis, Newmark average acceleration + Newton, with automatic step subdivision.
%   M a + C v + f(u) = pc + pat*hist(:,i) + fa(u,v,t)   (u relative to the supports; start from equilibrium u0, st0)
%   pat  ndof x k load patterns, hist  k x (ns+1) their time functions (ground motion enters as pat = -M.*r).
%   opt  C (optional damping matrix) | fpair [f1 f2] Hz for Rayleigh damping at ratio m.xi
%        aero     optional function handle fa = aero(u, v, t) (velocity-dependent wind forces, e.g. ts_aero); it is
%                 iterated inside the Newton loop (no tangent contribution: it is small against M/(beta dt^2))
%        outidx   DOFs whose TOTAL acceleration is returned in Y (a + gr*ag), with opt.gr (ndof x kg) and opt.ag (kg x (ns+1))
%        store    true: keep U, N, DJ, Rb (and Rg of a line model) at every opt.stride-th step
%        rec      optional function handle r = rec(u, info) (column vector) recorded every opt.recstride-th step
%                 in out.Rec (e.g. stress signals for fatigue, at a finer rate than the animation frames)
%        maxit    Newton iterations per step (25);  progress  optional function handle progress(fraction)
if nargin < 8, opt = struct(); end
n = m.ndof;  ns = size(hist,2)-1;  t = (0:ns)*dt;
if ~isfield(opt,'store'), opt.store = true; end
if ~isfield(opt,'stride'), opt.stride = 1; end
if ~isfield(opt,'maxit'), opt.maxit = 25; end
if ~isfield(opt,'outidx'), opt.outidx = []; end
if ~isfield(opt,'fpair'), opt.fpair = []; end
if ~isfield(opt,'aero'), opt.aero = []; end
if ~isfield(opt,'rec'), opt.rec = []; end
if ~isfield(opt,'recstride'), opt.recstride = 1; end
fa = opt.aero;  if isempty(fa), fa = @(u,v,tt) 0; end
[~,K0] = ts_assemble(u0,m,st0);
if isfield(opt,'C') && ~isempty(opt.C), C = opt.C;  fr = []; else, [C,fr] = ts_rayleigh(K0,m.M,m.xi,opt.fpair); end
u = u0;  v = zeros(n,1);  st = st0;
[f0,~,~,i0] = ts_assemble(u,m,st);
p = pc + pat*hist(:,1);  a = (p + fa(u,v,0) - f0)./m.M;
noi = numel(opt.outidx);  Y = zeros(noi,ns+1);
if noi > 0
    Y(:,1) = a(opt.outidx) + groundacc(opt,1);
end
hasRg = isfield(i0,'Rg');
nsave = floor(ns/opt.stride)+1;
if opt.store
    out.U = zeros(n,nsave);  out.N = zeros(m.nb,nsave);  out.DJ = zeros(m.nb,nsave);  out.Rb = zeros(3,nsave);  out.ts = zeros(1,nsave);
    out.U(:,1) = u;  out.N(:,1) = i0.N;  out.DJ(:,1) = st.dj;  out.Rb(:,1) = i0.Rb;  out.ts(1) = 0;
    if hasRg, out.Rg = zeros(3,size(i0.Rg,2),nsave);  out.Rg(:,:,1) = i0.Rg; end
end
if ~isempty(opt.rec)
    r0 = opt.rec(u,i0);  nrec = floor(ns/opt.recstride)+1;
    out.Rec = zeros(numel(r0),nrec);  out.Rec(:,1) = r0;  out.trec = (0:nrec-1)*opt.recstride*dt;  prec = 1;
end
Nmax = i0.N;  Nmin = i0.N;  Umax = abs(u);  DJmax = abs(st.dj);  nfail = 0;  nit_tot = 0;  Ein = 0;  Ed = 0;  Ek = zeros(1,ns+1);
Ek(1) = 0.5*sum(m.M.*v.^2);  psave = 1;
pstep = max(1, floor(ns/100));  hasp = isfield(opt,'progress') && ~isempty(opt.progress);
for i = 1:ns
    if hasp && mod(i,pstep) == 0, opt.progress(i/ns); end
    p0 = pc + pat*hist(:,i);  p1 = pc + pat*hist(:,i+1);
    vold = v;
    [ok,u,v,a,st,nit,info] = advance(m,C,fa,u,v,a,st,p0,p1,t(i),dt,0,opt.maxit);
    if ~ok, nfail = nfail+1; end
    nit_tot = nit_tot + nit;
    Nmax = max(Nmax,info.N);  Nmin = min(Nmin,info.N);  Umax = max(Umax,abs(u));  DJmax = max(DJmax,abs(st.dj));
    Ein = Ein + 0.5*dt*(p0'*vold + p1'*v);  Ed = Ed + 0.5*dt*(vold'*(C*vold) + v'*(C*v));  Ek(i+1) = 0.5*sum(m.M.*v.^2);
    if noi > 0, Y(:,i+1) = a(opt.outidx) + groundacc(opt,i+1); end
    if opt.store && mod(i,opt.stride) == 0
        psave = psave+1;  out.U(:,psave) = u;  out.N(:,psave) = info.N;  out.DJ(:,psave) = st.dj;  out.Rb(:,psave) = info.Rb;  out.ts(psave) = t(i+1);
        if hasRg, out.Rg(:,:,psave) = info.Rg; end
    end
    if ~isempty(opt.rec) && mod(i,opt.recstride) == 0
        prec = prec+1;  out.Rec(:,prec) = opt.rec(u,info);
    end
end
if opt.store
    out.U = out.U(:,1:psave);  out.N = out.N(:,1:psave);  out.DJ = out.DJ(:,1:psave);  out.Rb = out.Rb(:,1:psave);  out.ts = out.ts(1:psave);
    if hasRg, out.Rg = out.Rg(:,:,1:psave); end
end
out.t = t;  out.Y = Y;  out.Nmax = Nmax;  out.Nmin = Nmin;  out.Npk = max(abs(Nmax),abs(Nmin));  out.Umax = Umax;  out.DJmax = DJmax;
out.nfail = nfail;  out.nit = nit_tot;  out.freqs = fr;  out.Ein = Ein;  out.Edamp = Ed;  out.Ekin = Ek;  out.u = u;  out.v = v;  out.st = st;  out.C = C;
end

function ga = groundacc(opt,i)
if isfield(opt,'gr') && ~isempty(opt.gr), ga = opt.gr(opt.outidx,:)*opt.ag(:,i); else, ga = 0; end
end

function [ok,u,v,a,st,nit,info] = advance(m,C,fa,u,v,a,st,p0,p1,t0,dt,depth,maxit)
[ok,u1,v1,a1,st1,nit,info] = nm_step(m,C,fa,u,v,a,st,p1,t0+dt,dt,maxit);
if ok, u = u1;  v = v1;  a = a1;  st = st1;  return; end
if depth >= 6, return; end
pm = 0.5*(p0+p1);
[ok,um,vm,am,stm,n1,info] = advance(m,C,fa,u,v,a,st,p0,pm,t0,0.5*dt,depth+1,maxit);
if ~ok, nit = n1; return; end
[ok,u,v,a,st,n2,info] = advance(m,C,fa,um,vm,am,stm,pm,p1,t0+0.5*dt,0.5*dt,depth+1,maxit);
nit = n1+n2;
end

function [ok,uc,vc,ac,stn,nit,info] = nm_step(m,C,fa,u,v,a,st,p,t1,dt,maxit)
n = m.ndof;  c1 = 4/dt^2;  c2 = 2/dt;  uc = u;  ok = false;  nit = 0;  vc = v;  ac = a;  stn = st;  info = [];
Mm = spdiags(c1*m.M,0,n,n);
for it = 1:maxit
    acc = c1*(uc-u-dt*v) - a;  vel = c2*(uc-u) - v;
    [f,K,stn,info] = ts_assemble(uc,m,st);
    pa = p + fa(uc,vel,t1);
    R = m.M.*acc + C*vel + f - pa;
    sc = norm(pa) + norm(f) + norm(m.M.*acc) + norm(C*vel) + 1;
    if norm(R) < 1e-7*sc, ok = true;  nit = it;  vc = vel;  ac = acc;  return; end
    du = -((K + c2*C + Mm)\R);
    if any(~isfinite(du)), nit = it;  return; end
    uc = uc + du;
end
nit = maxit;
end
