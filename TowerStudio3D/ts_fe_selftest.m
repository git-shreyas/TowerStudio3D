function T = ts_fe_selftest(verbose)
%TS_FE_SELFTEST  Verification of the fibre-beam FE engine (ts_fe_*) against exact and benchmark solutions.
%   F1  rigid-body motion (large rotation + translation) gives no internal force
%   F2  tangent stiffness = central finite differences of the internal force (elastic and yielding)
%   F3  Euler column (pinned, angle section, minor axis): eigenvalue buckling load vs pi^2 EI/L^2, 1..8 elements
%   F4  cantilever roll-up: end moment 2 pi EI/L bends it into a full circle (half circle at pi EI/L)
%   F5  Lee's frame (NAFEMS NL7): limit load P L^2/EI = 18.552 and the snap-back after it (arc length)
%   F6  fixed-base portal frame, plastic collapse: sway mechanism H = 4 Mp/h (fibre plasticity, push-over; 12
%       cosine-spaced elements per column: displacement-based fibre elements reach a hinge mechanism from above)
%   F9  implicit dynamics (HHT-alpha): free-vibration period of the cantilever = its modal period
%   F8  imperfect pinned angle column (bow L/1000, yielding): collapse load independent of the mesh (6 vs 16)
%   F7  modal: first frequency of a cantilever vs the Euler-Bernoulli value 1.8751^2 sqrt(EI/(m L^4))/(2 pi)
%   F10 bolt-slip law of the FE connectors (ts_fe_slip) = joint law of the bar model (ts_joint_local, rigid bar)
%       on a growing cyclic slip path (+-3 mm: stick, slip, bearing)
%   F11 connectors and wire trusses (ts_fe_link): consistent tangent = central finite differences, at a trial
%       state where most bolted ends slip
%   F12 FE line section (FE towers + wires, ts_fe_line): nonlinear gravity state, mid-span tension of every wire
%       = the bar line model (ts_line_gravity); support reactions = applied gravity
%   F13 Craig-Bampton tower superelements of the FE galloping (ts_fe_galloping): static condensation exact, first
%       tower frequencies of the reduced model = the full FE model
%   T: table of rows {name, computed, reference, error, tolerance, pass}. The reference values are exact
%   solutions or published benchmarks; every "computed" value comes from running this code.
if nargin < 1, verbose = true; end
T = cell(0,6);
add = @(T, nm, v, r, err, tol) [T; {nm, v, r, err, tol, abs(err) <= tol}];

% ---------------- F1, F2: element patch tests
S = ts_section('L100x10');
D = member([0 0 0; 0.3 0.2 2.0], ts_fe_fibres(S), [1 0 0], [0 1 0], 210e9, 0.3, 1e20, 0.01, S.Jt, S.A, S.Juu + S.Jvv, 3);
D.oi = [0.02 -0.03 0.01];  D.oj = [-0.01 0.02 0.03];  D.bow = [0.004 0.002 0];  D.spacing = 0;
fe = ts_fe_mesh(D);  S0 = ts_fe_state(fe);
w = [0.7; -1.1; 0.4];  th = norm(w);  Wk = skw(w);  Rg = eye(3) + sin(th)/th*Wk + (1-cos(th))/th^2*Wk*Wk;
S1 = S0;  S1.U = fe.X0*Rg.' - fe.X0 + [1.5 -2 0.7];  S1.R = repmat(Rg,1,1,fe.nn);
f = ts_fe_asm(fe, S1);
T = add(T, 'F1 rigid-body force / EA', max(abs(f))/(210e9*S.A), 0, max(abs(f))/(210e9*S.A), 1e-12);
qs = mod((1:fe.ndof).'*0.6180339887498949 + 0.3, 1);      % deterministic: the same in MATLAB and Octave
da = 0.002*(2*qs - 1);  rr = fe.dofq > 3;  da(rr) = 0.03*(2*qs(rr) - 1);
for pl = [false true]
    fe2 = fe;  if pl, fe2.el.fy(:) = 355e6; da = 8*da; end
    S2 = ts_fe_state(fe2, S1, da);
    [~, K, ~, o] = ts_fe_asm(fe2, S2);  h = 1e-7;  Kfd = zeros(fe.ndof);
    for k = 1:fe.ndof
        e = zeros(fe.ndof,1);  e(k) = h;
        Kfd(:,k) = (ts_fe_asm(fe2, ts_fe_state(fe2, S2, e)) - ts_fe_asm(fe2, ts_fe_state(fe2, S2, -e)))/(2*h);
    end
    er = norm(full(K) - Kfd, 'fro')/norm(Kfd, 'fro');
    if pl, nm = sprintf('F2 tangent vs FD, yielding (%d/%d points)', nnz(o.yield), numel(o.yield)); else, nm = 'F2 tangent vs FD, elastic'; end
    T = add(T, nm, er, 0, er, 1e-4);
end

% ---------------- F3: Euler column, minor principal axis of an angle
L = 3;  E = 210e9;  Iv = S.A*S.rv^2;  Pe = pi^2*E*Iv/L^2;
for ne = [1 2 4 8]
    D = member([0 0 0; 0 0 L], ts_fe_fibres(S), [1 0 0], [0 1 0], E, 0.3, 1e20, 0.01, S.Jt, S.A, S.Juu + S.Jvv, ne);
    D.fix = [1 1 1 0 0 1; 1 1 0 0 0 0];  D.spacing = 0;
    fe = ts_fe_mesh(D);  p = zeros(fe.ndof,1);  p(fe.dof(2,3)) = -1;
    B = ts_fe_buckle(fe, p, 3);
    T = add(T, sprintf('F3 Euler column, %d equal element(s): Pcr/Pe', ne), B.lam(1)/Pe, 1, B.lam(1)/Pe - 1, ...
            10^-(log2(ne)+1) + 0.15*(ne == 1));
end

% ---------------- F4: cantilever roll-up (20 elements), load control
L = 1;  b = 0.05;  E = 210e9;  EI = E*b^4/12;
D = member([0 0 0; L 0 0], ts_fe_fibres(struct('type','rect','b',b,'h',b), 4), [0 1 0], [0 0 1], E, 0.3, 1e20, 0.01, ...
           0.1406*b^4, b^2, b^4/6, 20);
D.fix = [1 1 1 1 1 1; 0 0 0 0 0 0];
fe = ts_fe_mesh(D);  p = zeros(fe.ndof,1);  p(fe.dof(2,5)) = 2*pi*EI/L;
H = ts_fe_static(fe, zeros(fe.ndof,1), p/2, struct('method','load','lam_max',1,'dlam0',0.1,'tol',1e-8));
t5 = H.a(fe.dof(2,1:3),end).' + [L 0 0];  r5 = norm(t5 - [0 0 -2*L/pi])/L;      % +My curls the bar towards -z
T = add(T, sprintf('F4 roll-up, half circle (lam %.3f): |tip - exact|/L', H.lam(end)), r5, 0, r5, 2e-3);
H = ts_fe_static(fe, zeros(fe.ndof,1), p, struct('method','load','lam_max',1,'dlam0',0.05,'tol',1e-8));
t1 = H.a(fe.dof(2,1:3),end).' + [L 0 0];  r1 = norm(t1)/L;
T = add(T, sprintf('F4 roll-up, full circle (lam %.3f): |tip - root|/L', H.lam(end)), r1, 0, r1, 2e-3);

% ---------------- F5: Lee's frame (E 720, A 6, I 2, L 120; load 24 from the corner), arc length
E = 720;  Ls = 120;  sec = ts_fe_fibres(struct('type','rect','b',3,'h',2), 6);
Xj = [0 0 0; 0 0 Ls; 24 0 Ls; Ls 0 Ls];
D = struct('X', Xj, 'conn', [1 2; 2 3; 3 4], 'fib', {repmat({sec},3,1)}, ...
           'a1', repmat([0 1 0],3,1), 'a2', [1 0 0; 0 0 1; 0 0 1], 'E', E, 'G', E/2.6, 'fy', 1e20, 'hk', 0.01, ...
           'J', 4.7, 'A', 6, 'Ip', 6.5, 'rho', 1, 'cf', 1, 'nel', [10; 2; 8]);
D.fix = [1 1 1 0 0 0; 0 0 0 0 0 0; 0 0 0 0 0 0; 1 1 1 0 0 0];  D.fixall = [0 1 0 1 0 1];
fe = ts_fe_mesh(D);  p = zeros(fe.ndof,1);  p(fe.dof(3,3)) = -1;
H = ts_fe_static(fe, zeros(fe.ndof,1), p, struct('method','arc','lam_max',10,'dlam0',0.2,'drop',-Inf, ...
                 'nstep',300,'cdof',fe.dof(3,3),'umax',95));
pk = H.lam_lim*Ls^2/(E*2);
T = add(T, 'F5 Lee''s frame limit load P L^2/EI', pk, 18.552, pk/18.552 - 1, 5e-3);
kp = H.k_lim;  sb = kp > 0 && any(diff(-H.uc(kp:end)) < 0);   % the load-point deflection decreases again: snap-back
T = add(T, 'F5 Lee''s frame snap-back traced (1 = yes)', double(sb), 1, double(~sb), 0);

% ---------------- F6: fixed-base portal frame, plastic collapse (sway mechanism)
hc = 4;  sp = 6;  fy = 355e6;  bc = 0.1;  dc = 0.2;  Mp = fy*bc*dc^2/4;  Hu = 4*Mp/hc;
cs = ts_fe_fibres(struct('type','rect','b',bc,'h',dc), 10);  bs = ts_fe_fibres(struct('type','rect','b',0.2,'h',0.4), 10);
D = struct('X', [0 0 0; 0 0 hc; sp 0 hc; sp 0 0], 'conn', [1 2; 2 3; 3 4], 'fib', {{cs; bs; cs}}, ...
           'a1', repmat([0 1 0],3,1), 'a2', [1 0 0; 0 0 1; 1 0 0], 'E', 210e9, 'G', 80.8e9, 'fy', fy, 'hk', 1e-4, ...
           'J', [0.0002; 0.002; 0.0002], 'A', [0.02; 0.08; 0.02], 'Ip', 1e-4, 'rho', 7850, 'cf', 1, 'nel', [12; 6; 12]);
D.fix = [1 1 1 1 1 1; 0 0 0 0 0 0; 0 0 0 0 0 0; 1 1 1 1 1 1];  D.fixall = [0 1 0 1 0 1];
fe = ts_fe_mesh(D);  p = zeros(fe.ndof,1);  p(fe.dof(2,1)) = 1;
H = ts_fe_static(fe, zeros(fe.ndof,1), p, struct('method','disp','cdof',fe.dof(2,1),'du0',0.004,'umax',0.16, ...
                 'nstep',200,'drop',-Inf));
T = add(T, 'F6 portal collapse load H / (4 Mp/h)', max(H.lam)/Hu, 1, max(H.lam)/Hu - 1, 0.02);

% ---------------- F7: cantilever first frequency
L = 2;  b = 0.05;  E = 210e9;  rho = 7850;  EI = E*b^4/12;  mL = rho*b^2;
D = member([0 0 0; L 0 0], ts_fe_fibres(struct('type','rect','b',b,'h',b), 4), [0 1 0], [0 0 1], E, 0.3, 1e20, 0.01, ...
           0.1406*b^4, b^2, b^4/6, 16);
D.rho = rho;  D.fix = [1 1 1 1 1 1; 0 0 0 0 0 0];
fe = ts_fe_mesh(D);  [~, K] = ts_fe_asm(fe, ts_fe_state(fe));
R = ts_fe_modal(fe, K, 4);  f1 = 1.875104^2*sqrt(EI/(mL*L^4))/(2*pi);
T = add(T, 'F7 cantilever f1 / exact', R.f(1)/f1, 1, R.f(1)/f1 - 1, 5e-3);

% ---------------- F9: implicit dynamics, free vibration of the same cantilever (HHT, alpha = 0: no numerical damping)
rec = fe.dof(2,3);  [~, im] = max(abs(R.Phi(rec,1:2)));  ph = R.Phi(:,im);   % first bending mode in x-z
u0 = ph*(1e-3*L/ph(rec));  S0 = ts_fe_state(fe, ts_fe_state(fe), u0);       % released from tip deflection L/1000
Ts = 1/R.f(im);  t = 0:Ts/60:2.2*Ts;  p = zeros(fe.ndof,1);  p(rec) = 1;
Dy = ts_fe_dynamic(fe, zeros(fe.ndof,1), p, [], t, struct('alpha',0,'S0',S0,'rec',rec,'tol',1e-6));
z = Dy.u(1,:);  ic = find(z(1:end-1) > 0 & z(2:end) <= 0);              % downward zero crossings
tc = Dy.t(ic) + (Dy.t(ic+1) - Dy.t(ic)).*z(ic)./(z(ic) - z(ic+1));
Tn = mean(diff(tc));
T = add(T, 'F9 HHT free vibration: period / modal period', Tn/Ts, 1, Tn/Ts - 1, 2e-3);   % trapezoidal rule: +(w h)^2/12

% ---------------- F8: GMNIA column, mesh independence of the collapse load (buckling + yielding)
[Q, Lm] = eig([S.Juu S.Juv; S.Juv S.Jvv]);  [~, o] = sort(diag(Lm));  dmin = Q(:,o(1));  L = 2.5;  Npl = 355e6*S.A;  Nu = [0 0];
for i = 1:2
    D = member([0 0 0; 0 0 L], ts_fe_fibres(S), [1 0 0], [0 1 0], 210e9, 0.3, 355e6, 1e-3, S.Jt, S.A, S.Juu + S.Jvv, 6 + 10*(i-1));
    D.bow = L/1000*[dmin(1) dmin(2) 0];  D.fix = [1 1 1 0 0 1; 1 1 0 0 0 0];
    fe = ts_fe_mesh(D);  p = zeros(fe.ndof,1);  p(fe.dof(2,3)) = -1;
    H = ts_fe_static(fe, zeros(fe.ndof,1), p, struct('method','arc','lam_max',2*Npl,'dlam0',0.05*Npl,'drop',0.9,'nstep',150));
    Nu(i) = H.lam_peak_fit/Npl;
end
T = add(T, sprintf('F8 GMNIA angle column Nu/Npl, 6 el. (16 el.: %.4f)', Nu(2)), Nu(1), Nu(2), Nu(1)/Nu(2) - 1, 5e-3);

% ---------------- F10: bolt-slip law of the FE connectors = joint law of the bar model
P = ts_default_spec();  m = ts_build(P);  e = find(m.isj, 1);
q = struct('kj',m.kj(e),'Fy',m.Fy(e),'gap',m.gap(e),'kbr',m.kbr(e),'alpha',m.alpha,'nbw',m.nbw,'eps_s',m.eps_s,'sub',m.sub);
qb = struct('kb',1e15,'kj',q.kj,'Fy',q.Fy,'gap',q.gap,'kbr',q.kbr,'Nt',Inf,'Nc',Inf);
tt = linspace(0,1,401);  dpath = 3e-3*sin(4*pi*tt).*tt;
d0 = 0;  z0 = 0;  dj = 0;  zb = 0;  dp = 0;  dl = 0;  er = 0;  Nmx = 0;
for k = 2:numel(tt)
    [N1, ~, z0] = ts_fe_slip(dpath(k), d0, z0, q);  d0 = dpath(k);
    [N2, ~, dj, zb, dp] = ts_joint_local(dpath(k), dl, dj, zb, dp, qb, m.hk, m.alpha, m.nbw, m.eps_s, m.sub);  dl = dpath(k);
    er = max(er, abs(N1 - N2));  Nmx = max(Nmx, abs(N2));
end
T = add(T, 'F10 slip law vs bar joint law, +-3 mm cycles: max|dN|/max|N|', er/Nmx, 0, er/Nmx, 1e-5);

% ---------------- F11: connector + truss tangent vs finite differences (trial state, most ends slipping)
fe = ts_fe_tower(m, struct('imp',0,'nel',2));  S0 = ts_fe_state(fe);
qs = mod((1:fe.ndof).'*0.6180339887498949 + 0.3, 1);  rr = fe.dofq > 3;
da = 2e-3*(2*qs - 1);  da(rr) = 0.01*(2*qs(rr) - 1);
S2 = ts_fe_state(fe, S0, da);
[~, Kl, stl] = ts_fe_link(fe, S2);
v = mod((1:fe.ndof).'*0.7548776662466927 + 0.1, 1) - 0.5;  v(rr) = 0.05*v(rr);  v = v/norm(v);  h = 1e-7;
Kfd = (ts_fe_link(fe, ts_fe_state(fe, S2, h*v)) - ts_fe_link(fe, ts_fe_state(fe, S2, -h*v)))/(2*h);
er = norm(Kl*v - Kfd)/norm(Kl*v);  nsl = nnz(abs(stl.cz) > 0.9);
T = add(T, sprintf('F11 connector tangent vs FD (%d/%d ends slipping)', nsl, numel(stl.cz)), er, 0, er, 1e-5);

% ---------------- F12, F13: FE line section, gravity vs the bar line model; tower superelements
P.gal.dur = 0.2;
R = ts_fe_galloping(P);
ml = R.m;  Gb = ts_line_gravity(ml);
[~,~,~,o] = ts_fe_asm(R.fe, R.G.S);  [~,~,~,ib] = ts_assemble(Gb.u, ml, Gb.st);  er = 0;
for r = 1:numel(ml.wires)
    W = ml.wires(r);  b = W.sbars{ml.mspan};  bm = b(round(end/2));  it = find(R.fe.tr.bar == bm);
    er = max(er, abs(o.link.tN(it)/ib.N(bm) - 1));
end
T = add(T, 'F12 FE line gravity: wire tension FE / bar (worst)', 1 + er, 1, er, 2e-3);
[~, Rb] = ts_fe_react(R.fe, R.G.S);  Fz = -sum(R.G.p(R.fe.dofq == 3));
T = add(T, 'F12 FE line gravity: support reactions / weight', sum(Rb(:,4))/Fz, 1, sum(Rb(:,4))/Fz - 1, 1e-6);
T = add(T, 'F13 tower superelement: static condensation error', R.cb.err_static, 0, R.cb.err_static, 1e-8);
T = add(T, 'F13 tower superelement: f1..f3 / full FE (worst)', 1 + R.cb.err_f, 1, R.cb.err_f, 5e-3);

if verbose
    fprintf('\n  %-52s %14s %14s %11s %9s\n', 'Test', 'computed', 'reference', 'error', 'result');
    for i = 1:size(T,1)
        r = 'pass';  if ~T{i,6}, r = 'FAIL'; end
        fprintf('  %-52s %14.6g %14.6g %11.2e %9s\n', T{i,1}, T{i,2}, T{i,3}, T{i,4}, r);
    end
    fprintf('  %d of %d passed\n', nnz([T{:,6}]), size(T,1));
end
end

function D = member(X, F, a1, a2, E, nu, fy, hk, J, A, Ip, nel)
D = struct('X', X, 'conn', [1 2], 'fib', {{F}}, 'a1', a1, 'a2', a2, 'E', E, 'G', E/(2*(1+nu)), 'fy', fy, 'hk', hk, ...
           'J', J, 'A', A, 'Ip', Ip, 'rho', 7850, 'cf', 1, 'nel', nel);
D.fix = false(2,6);
end

function S = skw(w)
S = [0 -w(3) w(2); w(3) 0 -w(1); -w(2) w(1) 0];
end
