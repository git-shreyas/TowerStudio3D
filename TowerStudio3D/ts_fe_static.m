function H = ts_fe_static(fe, pc, pref, opt)
%TS_FE_STATIC  Nonlinear static analysis of a fibre-beam model (ts_fe_mesh): equilibrium f(u) = pc + lam*pref.
%   opt.method  'arc'  (default) arc length: Crisfield's cylindrical constraint, predictor sign from the previous
%                      step (Feng), so limit points, snap-through and snap-back are followed (post-buckling, collapse)
%               'load' load control (lam steps of opt.dlam0, adapted)
%               'disp' displacement control of DOF opt.cdof (steps of opt.du0; target opt.umax)
%   opt.lam_max  stop when lam reaches it (default 1; 'load' lands on it exactly)
%   opt.dlam0    first load step ('arc', 'load'; default lam_max/10)
%   opt.cdof     DOF recorded as the control displacement (and controlled with 'disp'); default: largest of K\pref
%   opt.umax     stop when |u(cdof)| exceeds it (default Inf)
%   opt.drop     after the peak, stop when lam < drop*peak (default 0.5; -Inf: never)
%   opt.nstep (200), opt.maxit (15), opt.nd (desired iterations, 5), opt.tol (relative residual, 1e-7),
%   (Newton with the consistent tangent; the update is halved, down to 1/16, while the residual stops falling,
%   which breaks the two-state cycling of fibres at the onset of yielding), opt.tol_accept (1e-5: a step whose
%   residual has stalled below this fraction of the load is accepted; H.nloose counts them),
%   opt.dsmax (largest arc length, default 10x the first), opt.S0 / opt.lam0 (starting state; default undeformed, 0)
%   opt.dlmax    largest load-factor increment of a step ('arc', 'load'; default Inf): a longer arc-length step is
%                shortened. Long steps can pass over a limit point without the path turning down, or produce a
%                limit point that shorter steps trace smoothly.
%   opt.equil0   (false) first bring opt.S0 to static equilibrium under pc + lam0*pref by Newton iterations at that
%                fixed load (for a state that comes from elsewhere, e.g. the end of a dynamic run); H.eq0 reports
%                ok, nit and res (relative residual reached). If it does not converge the path starts from opt.S0.
%   opt.store    keep the displacement vector of every step in H.a and the element results in H.N (mean axial
%                force), H.Mx (largest resultant bending moment), H.ep (largest plastic strain) (default true)
%   Returns H.lam, H.uc (control displacement), H.nit per step, H.a (ndof x steps), H.S (last state),
%   H.Speak / H.lam_peak / H.k_peak (state at the highest load factor), H.out (element output at H.S),
%   H.lam_lim / H.k_lim first limit point (first local maximum of lam, refined by a parabola through the three
%   steps around it; NaN if none), H.lam_peak_fit the highest lam refined the same way, H.s path length,
%   H.msg (why it stopped), H.ok (true unless it stopped on non-convergence before reaching a target).
if nargin < 4, opt = struct(); end
o = defaults(opt, fe, pref);
S = o.S0;  lam = o.lam0;  n = fe.ndof;
eq0 = struct('done', false, 'ok', true, 'nit', 0, 'res', NaN);  nl0 = 0;
if o.equil0
    [S, eq0.ok, eq0.nit, eq0.res, nl0] = equilibrate(fe, S, pc, pref, lam, o);  eq0.done = true;
end
W = ones(n,1);  W(fe.dofq > 3) = o.Lc^2;                  % arc-length metric (rotations scaled by a length)
[fi, K, ~, out] = ts_fe_asm(fe, S);
if isempty(o.cdof), dt0 = K \ pref; [~, o.cdof] = max(abs(dt0).*(fe.dofq <= 3)); end
c = o.cdof;
a0 = ts_fe_dofvec(fe, S);
H = struct('lam', lam, 'uc', a0(c), 's', 0, 'nit', 0, 'a', [], 'S', S, 'Speak', S, 'lam_peak', lam, 'k_peak', 1, ...
           'lam_lim', NaN, 'k_lim', 0, 'cdof', c, 'msg', '', 'ok', true, 'nfail', 0, 'nloose', nl0, 'eq0', eq0);
if o.store, H.a = a0;  [H.N, H.Mx, H.ep] = elres(out); end
ws = warning('off', 'all');  cl = onCleanup(@() warning(ws));
switch o.method
    case 'arc',  dt = K \ pref;  h = abs(o.dlam0)*sqrt(dt.'*(W.*dt));  hmax = o.dsmax;  if isempty(hmax), hmax = 10*h; end
    case 'load', h = o.dlam0;  hmax = Inf;
    case 'disp', h = o.du0;  hmax = 10*abs(h);
end
hmin = abs(h)*1e-5;  Dprev = [];  k = 1;  peaked = false;
while k < o.nstep
    Sc = S;  lamc = lam;  Kc = K;
    dt = Kc \ pref;
    switch o.method
        case 'load'
            dl = min([h, o.lam_max - lamc, o.dlmax]);
        case 'disp'
            dl = h/dt(c);
        case 'arc'
            if isempty(Dprev), sg = sign(o.dlam0); else, sg = sign(Dprev.'*(W.*dt)); end
            if sg == 0, sg = 1; end
            dl = sg*h/sqrt(dt.'*(W.*dt));
            if abs(dl) > o.dlmax, h = h*o.dlmax/abs(dl);  dl = sign(dl)*o.dlmax; end
    end
    Da = dl*dt;  lam = lamc + dl;  S = ts_fe_state(fe, Sc, Da);
    conv = false;  eta = 1;  rp = Inf;  rh = Inf(1,3);
    for it = 1:o.maxit
        [fi, K, stn, out] = ts_fe_asm(fe, S);
        r = pc + lam*pref - fi;
        fref = max([norm(pc + lam*pref), 1e-3*norm(pref), 1e-12]);
        if o.verbose, fprintf('   step %d it %2d  lam %.6f  |r|/fref %.3e  h %.3e\n', k, it, lam, norm(r)/fref, h); end
        if ~all(isfinite(r)), break; end
        if norm(r) <= o.tol*fref, conv = true; break; end
        % stalled at a residual floor (fibres in a forming hinge flip between their elastic and plastic branches):
        % accept once the residual is below opt.tol_accept and has stopped falling over the last three iterations
        if it >= 4 && norm(r) <= o.tol_accept*fref && norm(r) > 0.5*min(rh)
            conv = true;  H.nloose = H.nloose + 1;  break
        end
        rh = [rh(2:3), norm(r)];
        % damping: fibres that switch between their elastic and plastic branches on alternate iterations make
        % Newton cycle without converging; halve the update while the residual does not fall, restore it after
        if it > 2 && norm(r) > 0.7*rp, eta = max(eta/2, 1/16); else, eta = min(1, 2*eta); end
        rp = norm(r);
        x = K \ [r, pref];  dr = x(:,1);  dt = x(:,2);
        switch o.method
            case 'load'
                dli = 0;
            case 'disp'
                dli = (h - Da(c) - dr(c))/dt(c);
            case 'arc'
                b = Da + dr;
                a1 = dt.'*(W.*dt);  a2 = 2*dt.'*(W.*b);  a3 = b.'*(W.*b) - h^2;
                disc = a2^2 - 4*a1*a3;
                if disc >= 0
                    rt = (-a2 + [1 -1]*sqrt(disc))/(2*a1);
                    cs = [(b + rt(1)*dt).'*(W.*Da), (b + rt(2)*dt).'*(W.*Da)];
                    [~, ib] = max(cs);  dli = rt(ib);
                else
                    dli = -(Da.'*(W.*dr))/(Da.'*(W.*dt));          % fall back on the normal plane
                end
        end
        da = eta*(dr + dli*dt);  dli = eta*dli;
        if ~all(isfinite(da)), break; end
        Da = Da + da;  lam = lam + dli;  S = ts_fe_state(fe, S, da);
        if norm(r) <= 1e-3*fref && norm(da) <= 1e-13*norm(Da)  % round-off floor reached: accept
            [~, K, stn, out] = ts_fe_asm(fe, S);  conv = true;  break
        end
    end
    if conv
        S.st = stn;  k = k + 1;  Dprev = Da;
        av = ts_fe_dofvec(fe, S);
        H.lam(k) = lam;  H.uc(k) = av(c);  H.nit(k) = it;  H.s(k) = H.s(k-1) + sqrt(Da.'*(W.*Da));
        if o.store, H.a(:,k) = av;  [H.N(:,k), H.Mx(:,k), H.ep(:,k)] = elres(out); end
        if lam > H.lam_peak, H.lam_peak = lam;  H.Speak = S;  H.k_peak = k; end
        if lam < H.lam(k-1) - 1e-12*abs(lam)
            if ~peaked && k > 2, H.k_lim = k-1;  H.lam_lim = vertex(H.s(k-2:k), H.lam(k-2:k)); end
            peaked = true;
        end
        h = sign(h)*min(abs(h)*min(2, max(0.5, sqrt(o.nd/max(it,1)))), abs(hmax));
        if strcmp(o.method,'load') && lam >= o.lam_max - 1e-12, H.msg = 'reached lam_max'; break; end
        if strcmp(o.method,'arc') && lam >= o.lam_max, H.msg = 'reached lam_max'; break; end
        if abs(av(c)) >= o.umax, H.msg = 'reached umax'; break; end
        if peaked && lam < o.drop*H.lam_peak, H.msg = 'load dropped after the peak'; break; end
    else
        S = Sc;  lam = lamc;  K = Kc;  h = h/2;  H.nfail = H.nfail + 1;
        if abs(h) < hmin, H.msg = 'no convergence (step too small)'; H.ok = false; break; end
    end
end
if isempty(H.msg), H.msg = 'step limit'; end
kp = H.k_peak;  H.lam_peak_fit = H.lam_peak;
if kp > 1 && kp < numel(H.lam), H.lam_peak_fit = vertex(H.s(kp-1:kp+1), H.lam(kp-1:kp+1)); end
[~, ~, ~, H.out] = ts_fe_asm(fe, S);
H.S = S;
end

function [S, conv, it, rel, loose] = equilibrate(fe, S0, pc, pref, lam, o)
% Newton iterations at the fixed load pc + lam*pref from S0 (its committed history kept), with the damping and
% acceptance rules of the path; S0 is returned unchanged if they do not converge
S = S0;  conv = false;  loose = 0;  eta = 1;  rp = Inf;  rh = Inf(1,3);  rel = NaN;  Dt = zeros(fe.ndof,1);  it = 0;
p = pc + lam*pref;  fref = max([norm(p), 1e-3*norm(pref), 1e-12]);
for it = 1:o.maxit
    [fi, K, stn] = ts_fe_asm(fe, S);
    r = p - fi;  rel = norm(r)/fref;
    if ~all(isfinite(r)), break; end
    if norm(r) <= o.tol*fref, conv = true;  break; end
    if it >= 4 && norm(r) <= o.tol_accept*fref && norm(r) > 0.5*min(rh), conv = true;  loose = 1;  break; end
    rh = [rh(2:3), norm(r)];
    if it > 2 && norm(r) > 0.7*rp, eta = max(eta/2, 1/16); else, eta = min(1, 2*eta); end
    rp = norm(r);
    da = eta*(K \ r);
    if ~all(isfinite(da)), break; end
    Dt = Dt + da;  S = ts_fe_state(fe, S, da);
    if norm(r) <= 1e-3*fref && norm(da) <= 1e-13*norm(Dt)   % round-off floor reached: accept
        [fi, ~, stn] = ts_fe_asm(fe, S);  rel = norm(p - fi)/fref;  conv = true;  break
    end
end
if conv, S.st = stn; else, S = S0; end
end

function [N, Mx, ep] = elres(out)
if ~isfield(out,'N'), N = [];  Mx = [];  ep = [];  return; end
N = mean(out.N,1).';  Mx = max(sqrt(out.Mz.^2 + out.My.^2),[],1).';  ep = max(out.ep,[],1).';
end

function v = vertex(s, l)
% maximum of the parabola through three points (s, l); the middle value if they are not concave
s = s(:);  l = l(:);  v = l(2);
A = [s.^2, s, ones(3,1)];
if rcond(A) < 1e-14, return; end
c = A \ l;
if c(1) < 0
    sv = -c(2)/(2*c(1));
    if sv >= s(1) && sv <= s(3), v = c(1)*sv^2 + c(2)*sv + c(3); end
end
v = max(v, l(2));
end

function o = defaults(opt, fe, pref)
o = struct('method','arc','lam_max',1,'dlam0',[],'cdof',[],'umax',Inf,'drop',0.5,'nstep',200,'maxit',15, ...
           'nd',5,'tol',1e-7,'tol_accept',1e-5,'dsmax',[],'S0',[],'lam0',0,'store',true,'du0',[],'Lc',[],'verbose',false,'equil0',false,'dlmax',Inf);
f = fieldnames(opt);
for i = 1:numel(f), o.(f{i}) = opt.(f{i}); end
if isempty(o.dlam0), o.dlam0 = o.lam_max/10; end
if isempty(o.S0), o.S0 = ts_fe_state(fe); end
if isempty(o.Lc), o.Lc = mean(fe.el.l0); end
if strcmp(o.method,'disp')
    if isempty(o.cdof), error('ts_fe_static:cdof','Displacement control needs opt.cdof.'); end
    if isempty(o.du0), o.du0 = o.umax/20; end
end
if norm(pref) == 0, error('ts_fe_static:pref','Reference load is zero.'); end
end
