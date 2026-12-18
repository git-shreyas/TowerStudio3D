function R = ts_static(m, pc, pref, opt)
%TS_STATIC  Incremental-iterative nonlinear static analysis (large displacements, bolt slip, yield/buckling caps).
%   Solves  f(u) = pc + lam*pref  along a path of control targets.
%     opt.mode    'load' : lam is the control variable;  'disp' : u(opt.cdof) is the control variable (follows softening)
%     opt.targets vector of successive control targets (monotonic push: one value; cyclic: several, e.g. [d -d d 0])
%     opt.u0, opt.st0, opt.lam0   starting equilibrium (defaults: undeformed, virgin, 0)
%     opt.ds0, opt.dsmax, opt.dsmin  step size (in control units), opt.maxit, opt.tol, opt.maxsteps
%   Returns history arrays per converged increment: lam, ctrl, U, Rb (support reactions), N, DJ (joint slip), counts and events.
if nargin < 4, opt = struct(); end
n = m.ndof;
o = defaults(opt, m);
u = o.u0;  st = o.st0;  lam = o.lam0;
if strcmp(o.mode,'disp'), ctrl = u(o.cdof); else, ctrl = lam; end
H = struct('lam',lam,'ctrl',ctrl,'U',u,'Rb',zeros(3,1),'N',zeros(m.nb,1),'DJ',st.dj,'nit',0,'ny',0,'nbk',0,'nsl',0);
[~,~,~,i0] = ts_assemble(u,m,st);  H.Rb = i0.Rb;  H.N = i0.N;
hasRg = isfield(i0,'Rg');  if hasRg, H.Rg = i0.Rg; end
ev = struct('step',{},'lam',{},'bar',{},'type',{});   % first yield / buckling / slip events
seen = false(m.nb,3);
ws = warning('off','all');  cl = onCleanup(@() warning(ws));
ds = o.ds0;  ti = 1;  nstep = 0;  failed = false;  msg = '';
T = o.targets(:);
while ti <= numel(T)
    tgt = T(ti);  dirn = sign(tgt - ctrl);
    if dirn == 0, ti = ti+1; continue; end
    dsi = min(ds, abs(tgt-ctrl));  cn = ctrl + dirn*dsi;
    [ok,un,lamn,stn,nit,info] = solve_inc(m,pc,pref,u,lam,st,cn,o);
    if ok
        nstep = nstep+1;  u = un;  lam = lamn;  st = stn;  ctrl = cn;
        sl = abs(st.z) > 0.9 & m.isj;
        bk = (info.N <= -0.999*m.Nc) & isfinite(m.Nc);  ty = (info.N >= 0.999*m.Nt) & isfinite(m.Nt);
        H.lam(end+1) = lam;  H.ctrl(end+1) = ctrl;  H.U(:,end+1) = u;  H.Rb(:,end+1) = info.Rb;
        H.N(:,end+1) = info.N;  H.DJ(:,end+1) = st.dj;  H.nit(end+1) = nit;
        if hasRg, H.Rg(:,:,end+1) = info.Rg; end
        H.ny(end+1) = nnz(ty|bk);  H.nbk(end+1) = nnz(bk);  H.nsl(end+1) = nnz(sl);
        flags = [sl, ty, bk];
        for kk = 1:3
            new = flags(:,kk) & ~seen(:,kk);
            for b = find(new).'
                ev(end+1) = struct('step',nstep,'lam',lam,'bar',b,'type',kk); %#ok<AGROW>
            end
            seen(:,kk) = seen(:,kk) | flags(:,kk);
        end
        if abs(ctrl-tgt) <= 1e-12*max(1,abs(tgt)), ti = ti+1; end
        if nit <= 5, ds = min(ds*1.5, o.dsmax); end
        if nstep >= o.maxsteps, failed = true; msg = 'maximum number of steps reached'; break; end
    else
        ds = ds/2;
        if ds < o.dsmin, failed = true; msg = sprintf('no convergence at control value %.4g (step below minimum)',ctrl); break; end
    end
end
R = H;  R.u = u;  R.st = st;  R.events = ev;  R.failed = failed;  R.msg = msg;  R.nsteps = nstep;
end

function [ok,un,lamn,stn,nit,info] = solve_inc(m,pc,pref,u,lam,st,cn,o)
n = m.ndof;  un = u;  stn = st;  info = [];  nit = 0;
if strcmp(o.mode,'load'), lamn = cn; else, lamn = lam; end
ok = false;  nprev = Inf;
for it = 1:o.maxit
    [f,K,stn,info] = ts_assemble(un,m,st);
    pext = pc + lamn*pref;
    Rr = f - pext;  nr = norm(Rr);  sc = max(1, norm(pext));
    if strcmp(o.mode,'load'), cok = true; else, cok = abs(un(o.cdof)-cn) < 1e-9*(1+abs(cn)); end
    if nr < o.tol*sc && cok, ok = true;  nit = it-1;  return; end
    if nr > 1e3*nprev && it > 3, return; end
    nprev = nr;
    if strcmp(o.mode,'load')
        du = -(K\Rr);
        if any(~isfinite(du)), return; end
        un = un + du;
    else
        Kb = [K, -sparse(pref); sparse(1,o.cdof,1,1,n), 0];
        sol = Kb\[-Rr; cn-un(o.cdof)];
        if any(~isfinite(sol)), return; end
        un = un + sol(1:n);  lamn = lamn + sol(end);
    end
end
nit = o.maxit;
end

function o = defaults(opt,m)
o.mode = 'load';  o.targets = 1;  o.u0 = zeros(m.ndof,1);  o.st0 = ts_state0(m);  o.lam0 = 0;
o.cdof = 1;  o.ds0 = 0.1;  o.dsmax = 0.25;  o.dsmin = 1e-8;  o.maxit = 25;  o.tol = 1e-7;  o.maxsteps = 3000;
fn = fieldnames(opt);
for i = 1:numel(fn), o.(fn{i}) = opt.(fn{i}); end
if strcmp(o.mode,'disp') && ~isfield(opt,'ds0'), o.ds0 = 1e-3; o.dsmax = 5e-3; end
end
