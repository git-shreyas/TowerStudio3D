function R = ts_fe_dynamic(fe, pc, pref, gfun, t, opt)
%TS_FE_DYNAMIC  Implicit nonlinear dynamics of a fibre-beam model: HHT-alpha (Hilber-Hughes-Taylor) with
%   Newton iterations on every step.
%     M a + C v + f(u) = pc + g(t) pref - M r ag(t)
%   M lumped mass (fe.M: translational and isotropic rotary inertia, so the rotational equations stay linear in the
%   spatial angular velocity), C Rayleigh damping, f(u) the co-rotational fibre-beam internal force; rotations are
%   updated multiplicatively with the spatial spin increment of the step.
%   gfun  load-time function handle g(t) (or [] for none); t time vector (constant step)
%   opt.alpha  HHT parameter in [-1/3, 0] (default -0.05: slight damping of spurious high modes)
%   opt.xi, opt.fr  Rayleigh damping ratio and the two frequencies [Hz] where it applies (default 0)
%   opt.ag, opt.r  ground acceleration history (numel(t) x 1) and influence vector (ndof x 1)
%   opt.S0, opt.v0 starting state and velocity (default: undeformed, at rest); opt.a0 starting acceleration
%   (default from the out-of-balance force; zeros to start from a static state); opt.rec DOFs to record (default all)
%   opt.tol (1e-6), opt.maxit (20); a step that does not converge is retried as opt.nsub sub-steps in turn
%   (default [2 4 8]; R.nsub);
%   as in ts_fe_static the Newton update is damped while the residual stops
%   falling, and a step whose residual has stalled below opt.tol_accept (1e-4) is accepted
%   Returns R.t, R.u (numel(rec) x nt) displacements (rotation vectors on rotational DOFs), R.ep max plastic
%   strain per step, R.S final state, R.nit iterations per step, R.ok.
if nargin < 6, opt = struct(); end
d = struct('alpha',-0.05,'xi',0,'fr',[],'ag',[],'r',[],'S0',[],'v0',[],'rec',[],'tol',1e-6,'tol_accept',1e-4,'maxit',20,'verbose',false,'a0',[],'nsub',[2 4 8]);
f = fieldnames(opt);  for i = 1:numel(f), d.(f{i}) = opt.(f{i}); end
o = d;  n = fe.ndof;  nt = numel(t);  h = t(2) - t(1);
al = o.alpha;  be = (1 - al)^2/4;  ga = 0.5 - al;
S = o.S0;  if isempty(S), S = ts_fe_state(fe); end
v = o.v0;  if isempty(v), v = zeros(n,1); end
rec = o.rec;  if isempty(rec), rec = (1:n).'; end
M = fe.M;
[fi, K] = ts_fe_asm(fe, S);
C = sparse(n,n);  a0 = 0;  a1 = 0;
if o.xi > 0
    w = 2*pi*o.fr(:);  ab = [1./(2*w), w/2] \ (o.xi*ones(2,1));  a0 = ab(1);  a1 = ab(2);
    C = a0*spdiags(M,0,n,n) + a1*K;
end
F = @(k) pc + gval(gfun, t(k))*pref - agterm(o, M, k);
Fn = F(1);
acc = (Fn - fi - C*v)./M;
if ~isempty(o.a0), acc = o.a0; end                         % e.g. zeros: start at rest from a static state
R = struct('t', t(:).', 'u', zeros(numel(rec), nt), 'ep', zeros(1,nt), 'nit', zeros(1,nt), 'nsub', ones(1,nt), 'ok', true, 'msg', '');
a = ts_fe_dofvec(fe, S);  R.u(:,1) = a(rec);
ws = warning('off','all');  cl = onCleanup(@() warning(ws));
for k = 2:nt
    Fk = F(k);
    [ok, Sx, vx, ax, fx, it, out] = hstep(fe, S, v, acc, fi, Fn, Fk, h, M, C, al, be, ga, o, n, t(k));
    if ~ok                                                 % sub-steps (load interpolated linearly)
        for ns = o.nsub(:).'
            Sx = S;  vx = v;  ax = acc;  fx = fi;  Fx = Fn;  ok = true;
            for j = 1:ns
                Fj = Fn + (Fk - Fn)*j/ns;
                [ok, Sx, vx, ax, fx, it, out] = hstep(fe, Sx, vx, ax, fx, Fx, Fj, h/ns, M, C, al, be, ga, o, n, t(k));
                if ~ok, break; end
                Fx = Fj;
            end
            if ok, R.nsub(k) = ns;  break; end
        end
    end
    if ~ok, R.ok = false;  R.msg = sprintf('no convergence at t = %g', t(k));  R.t = R.t(1:k-1);  R.u = R.u(:,1:k-1);
        R.ep = R.ep(1:k-1);  R.nit = R.nit(1:k-1);  R.nsub = R.nsub(1:k-1);  break; end
    S = Sx;  v = vx;  acc = ax;  fi = fx;  Fn = Fk;
    a = ts_fe_dofvec(fe, S);  R.u(:,k) = a(rec);  R.ep(k) = max(out.ep(:));  R.nit(k) = it;
end
R.S = S;  R.v = v;  R.acc = acc;
end

function [conv, Sn, vn, an, fn, it, out] = hstep(fe, S, v, acc, fi, Fn, Fk, h, M, C, al, be, ga, o, n, tk)
% one HHT-alpha step of length h from (S, v, acc), loads Fn (start) and Fk (end)
Dl = h*v + h^2*(0.5 - be)*acc;  Sn = ts_fe_state(fe, S, Dl);  Da = Dl;
conv = false;  eta = 1;  rp = Inf;  rh = Inf(1,3);  vn = v;  an = acc;  fn = fi;  out = [];
for it = 1:o.maxit
    [fn, Kn, stn, out] = ts_fe_asm(fe, Sn);
    an = (Da - h*v - h^2*(0.5 - be)*acc)/(be*h^2);
    vn = v + h*((1 - ga)*acc + ga*an);
    r = (1 + al)*Fk - al*Fn - M.*an - (1 + al)*(C*vn + fn) + al*(C*v + fi);
    sc = max([norm(Fk), norm(M.*an), norm(fn), 1e-12]);
    if o.verbose, fprintf('   t %.4f h %.2e it %2d |r|/sc %.3e\n', tk, h, it, norm(r)/sc); end
    if ~all(isfinite(r)), break; end
    if norm(r) <= o.tol*sc, conv = true; break; end
    if it >= 4 && norm(r) <= o.tol_accept*sc && norm(r) > 0.5*min(rh), conv = true; break; end   % stalled (see ts_fe_static)
    rh = [rh(2:3), norm(r)];
    if it > 2 && norm(r) > 0.7*rp, eta = max(eta/2, 1/16); else, eta = min(1, 2*eta); end
    rp = norm(r);
    Ke = spdiags(M/(be*h^2), 0, n, n) + (1 + al)*(ga/(be*h)*C + Kn);
    dd = eta*(Ke \ r);
    if ~all(isfinite(dd)), break; end
    Da = Da + dd;  Sn = ts_fe_state(fe, Sn, dd);
    if norm(r) <= 1e-3*sc && norm(dd) <= 1e-12*norm(Da)          % round-off floor reached: accept
        [fn, ~, stn, out] = ts_fe_asm(fe, Sn);
        an = (Da - h*v - h^2*(0.5 - be)*acc)/(be*h^2);  vn = v + h*((1 - ga)*acc + ga*an);  conv = true;  break
    end
end
if conv, Sn.st = stn; end
end

function g = gval(gfun, t)
if isempty(gfun), g = 0; else, g = gfun(t); end
end
function p = agterm(o, M, k)
if isempty(o.ag), p = 0; else, p = M.*o.r*o.ag(k); end
end
