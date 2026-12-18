function [fg, Kg, stn, out] = ts_fe_elem(fe, U, R, st, given)
%TS_FE_ELEM  Geometrically exact co-rotational 3D beam elements with fibre sections (all elements at once).
%   Co-rotational formulation of Crisfield (1990) and Battini & Pacoste (2002): the element frame follows the
%   chord and the mean of the two nodal triads, so rigid-body motions of any size give no strain. The local
%   element (7 DOF: elongation and the two end rotation vectors) has linear axial and cubic (Hermite) transverse
%   interpolation plus the second-order axial strain (the mean of (v'^2 + w'^2)/2 along the element), which gives
%   the consistent geometric stiffness: a few elements per member resolve member buckling.
%   Sections are integrated by fibres (elastic-plastic steel, linear kinematic hardening) at three Gauss-Lobatto
%   points (both ends and the middle) of every element, so yielding spreads through the section and along the
%   member. Torsion is elastic (G J). Rigid end offsets (eccentric bolted connections) are exact.
%   U (nn x 3) nodal translations, R (3 x 3 x nn) nodal rotations from the initial configuration (spatial),
%   st.ep, st.al (nf x 3 x ne) committed plastic strain and back stress of every fibre.
%   given (optional) struct with fl (7 x ne) local end forces: only the geometric (initial-stress) stiffness at
%   this configuration is returned (used for linear buckling).
%   fg (12 x ne) element forces on the node DOFs [ux uy uz rx ry rz] at both ends (global),
%   Kg (12 x 12 x ne) consistent tangent (not symmetric away from equilibrium: spin variables),
%   stn trial fibre state, out: fl local forces [N m1 m2], N/Mz/My at the 3 points, yield flags, B, Kl.
el = fe.el;  ne = numel(el.l0);  nf = size(el.yf,1);
geo = nargin >= 5 && ~isempty(given);
n1 = el.n1;  n2 = el.n2;  l0 = el.l0;
R1 = R(:,:,n1);  R2 = R(:,:,n2);
c1 = mv(R1, el.o1);  c2 = mv(R2, el.o2);
x1 = fe.X0(n1,:).' + U(n1,:).' + c1;  x2 = fe.X0(n2,:).' + U(n2,:).' + c2;
d = x2 - x1;  ln = sqrt(sum(d.^2,1));  r1 = d./ln;
e0y = reshape(el.E0(:,2,:), 3, ne);
q1 = mv(R1, e0y);  q2 = mv(R2, e0y);  q = 0.5*(q1 + q2);
r3 = cr(r1, q);  r3 = r3./sqrt(sum(r3.^2,1));  r2 = cr(r3, r1);
Rr = reshape([r1; r2; r3], 3, 3, ne);
t1 = logm3(mtm(Rr, mm(R1, el.E0)));  t2 = logm3(mtm(Rr, mm(R2, el.E0)));
ub = ln - l0;

% ---------------- local element: fibre sections at Gauss-Lobatto points 0, 1/2, 1
xi = [0; 0.5; 1];  wg = [1; 4; 1]/6;  ag = 6*xi - 4;  bg = 6*xi - 2;  ng = 3;
H = zeros(7);  H([3 4 6 7],[3 4 6 7]) = [4 0 -1 0; 0 4 0 -1; -1 0 4 0; 0 -1 0 4]/30;
GJ = el.G.*el.J;
stn = st;  out = struct();
if ~geo
    eav = ub./l0 + (2*t1(3,:).^2 - t1(3,:).*t2(3,:) + 2*t2(3,:).^2 + 2*t1(2,:).^2 - t1(2,:).*t2(2,:) + 2*t2(2,:).^2)/30;
    kz = (ag.*t1(3,:) + bg.*t2(3,:))./l0;  ky = (ag.*t1(2,:) + bg.*t2(2,:))./l0;     % ng x ne
    yf = reshape(el.yf, nf, 1, ne);  zf = reshape(el.zf, nf, 1, ne);  af = reshape(el.af, nf, 1, ne);
    ef = reshape(eav,1,1,ne) - yf.*reshape(kz,1,ng,ne) + zf.*reshape(ky,1,ng,ne);   % fibre strains nf x ng x ne
    E = reshape(el.E,1,1,ne);  Hk = reshape(el.Hk,1,1,ne);  fy = reshape(el.fy,1,1,ne);
    str = E.*(ef - st.ep);  xs = str - st.al;  fyl = abs(xs) - fy;  yl = fyl > 0;
    dg = max(fyl,0)./(E + Hk);  sg = sign(xs);
    stn.ep = st.ep + dg.*sg;  stn.al = st.al + Hk.*dg.*sg;
    sig = str - E.*dg.*sg;  Et = E - yl.*(E.^2./(E + Hk));
    sa = sig.*af;  ea = Et.*af;
    N = reshape(sum(sa,1), ng, ne);  Mz = -reshape(sum(sa.*yf,1), ng, ne);  My = reshape(sum(sa.*zf,1), ng, ne);
    k11 = sum(ea,1);  k12 = -sum(ea.*yf,1);  k13 = sum(ea.*zf,1);
    k22 = sum(ea.*yf.^2,1);  k23 = -sum(ea.*yf.*zf,1);  k33 = sum(ea.*zf.^2,1);       % 1 x ng x ne
    Nb = wg.'*N;
    fl = zeros(7,ne);
    fl(1,:) = Nb;
    fl(3,:) = l0.*Nb.*(4*t1(2,:) - t2(2,:))/30 + (wg.*ag).'*My;
    fl(4,:) = l0.*Nb.*(4*t1(3,:) - t2(3,:))/30 + (wg.*ag).'*Mz;
    fl(6,:) = l0.*Nb.*(4*t2(2,:) - t1(2,:))/30 + (wg.*bg).'*My;
    fl(7,:) = l0.*Nb.*(4*t2(3,:) - t1(3,:))/30 + (wg.*bg).'*Mz;
    fl(2,:) = GJ.*(t1(1,:) - t2(1,:))./l0;  fl(5,:) = -fl(2,:);
    Kl = zeros(7,7,ne);
    r0 = zeros(1,7,ne);  r0(1,1,:) = 1./l0;
    r0(1,3,:) = (4*t1(2,:) - t2(2,:))/30;  r0(1,4,:) = (4*t1(3,:) - t2(3,:))/30;
    r0(1,6,:) = (4*t2(2,:) - t1(2,:))/30;  r0(1,7,:) = (4*t2(3,:) - t1(3,:))/30;
    for g = 1:ng
        B = zeros(3,7,ne);  B(1,:,:) = r0;
        B(2,4,:) = ag(g)./l0;  B(2,7,:) = bg(g)./l0;  B(3,3,:) = ag(g)./l0;  B(3,6,:) = bg(g)./l0;
        ks = [k11(1,g,:) k12(1,g,:) k13(1,g,:); k12(1,g,:) k22(1,g,:) k23(1,g,:); k13(1,g,:) k23(1,g,:) k33(1,g,:)];
        Kl = Kl + reshape(wg(g)*l0,1,1,ne).*bmm(bt(B), bmm(ks, B));
    end
    Kl = Kl + H.*reshape(l0.*Nb,1,1,ne);
    Kl(2,2,:) = Kl(2,2,:) + reshape(GJ./l0,1,1,ne);  Kl(5,5,:) = Kl(5,5,:) + reshape(GJ./l0,1,1,ne);
    Kl(2,5,:) = Kl(2,5,:) - reshape(GJ./l0,1,1,ne);  Kl(5,2,:) = Kl(5,2,:) - reshape(GJ./l0,1,1,ne);
    out.N = N;  out.Mz = Mz;  out.My = My;
    out.yield = reshape(any(yl,1), ng, ne);
    out.ep = reshape(max(abs(stn.ep),[],1), ng, ne);
    out.Kl = Kl;
else
    fl = given.fl;  Nb = fl(1,:);
    Kl = H.*reshape(l0.*Nb,1,1,ne);
end
out.fl = fl;  out.ln = ln;  out.t1 = t1;  out.t2 = t2;

% ---------------- from local rotation vectors to local spins (Battini & Pacoste 2002)
[Ti1, Kh1] = tsi(t1, fl(2:4,:));  [Ti2, Kh2] = tsi(t2, fl(5:7,:));
Bl = zeros(7,7,ne);  Bl(1,1,:) = 1;  Bl(2:4,2:4,:) = Ti1;  Bl(5:7,5:7,:) = Ti2;
fa = [fl(1,:); mtv(Ti1, fl(2:4,:)); mtv(Ti2, fl(5:7,:))];
Ka = bmm(bt(Bl), bmm(Kl, Bl));
Ka(2:4,2:4,:) = Ka(2:4,2:4,:) + Kh1;  Ka(5:7,5:7,:) = Ka(5:7,5:7,:) + Kh2;

% ---------------- from local spins to the 12 element-end DOFs (expressed in the element frame)
ql = mtv(Rr, q);  q1l = mtv(Rr, q1);  q2l = mtv(Rr, q2);
eta = ql(1,:)./ql(2,:);
GT = zeros(3,12,ne);
GT(1,3,:) = eta./ln;  GT(1,4,:) = 0.5*q1l(2,:)./ql(2,:);  GT(1,5,:) = -0.5*q1l(1,:)./ql(2,:);
GT(1,9,:) = -eta./ln; GT(1,10,:) = 0.5*q2l(2,:)./ql(2,:); GT(1,11,:) = -0.5*q2l(1,:)./ql(2,:);
GT(2,3,:) = 1./ln;  GT(2,9,:) = -1./ln;  GT(3,2,:) = -1./ln;  GT(3,8,:) = 1./ln;
P = zeros(6,12,ne);  I3 = repmat(eye(3),1,1,ne);
P(1:3,4:6,:) = I3;  P(4:6,10:12,:) = I3;  P(1:3,:,:) = P(1:3,:,:) - GT;  P(4:6,:,:) = P(4:6,:,:) - GT;
Ba = zeros(7,12,ne);  Ba(1,1,:) = -1;  Ba(1,7,:) = 1;  Ba(2:7,:,:) = P;
f12 = mtv(Ba, fa);
m6 = fa(2:7,:);  n12 = mtv(P, m6);
Q = [skew(n12(1:3,:)); skew(n12(4:6,:)); skew(n12(7:9,:)); skew(n12(10:12,:))];
s = m6(1:3,:) + m6(4:6,:);
a = [zeros(1,ne); (eta.*s(1,:) + s(2,:))./ln; s(3,:)./ln];
Ga = mtv(GT, a);
Km = -bmm(Q, GT);
Km(:,1,:) = Km(:,1,:) - reshape(Ga,12,1,ne);  Km(:,7,:) = Km(:,7,:) + reshape(Ga,12,1,ne);
iN = reshape(fa(1,:)./ln,1,1,ne);
for k = [2 3]
    Km(k,k,:) = Km(k,k,:) + iN;  Km(k+6,k+6,:) = Km(k+6,k+6,:) + iN;
    Km(k,k+6,:) = Km(k,k+6,:) - iN;  Km(k+6,k,:) = Km(k+6,k,:) - iN;
end
K12 = bmm(bt(Ba), bmm(Ka, Ba)) + Km;

% ---------------- to global axes, then through the rigid end offsets to the nodes
Eb = zeros(12,12,ne);
for b = 0:3, Eb(3*b+(1:3), 3*b+(1:3), :) = Rr; end
fe12 = mv(Eb, f12);
Ke = bmm(Eb, bmm(K12, bt(Eb)));
T = repmat(eye(12),1,1,ne);  T(1:3,4:6,:) = -skew(c1);  T(7:9,10:12,:) = -skew(c2);
fg = mtv(T, fe12);
Kg = bmm(bt(T), bmm(Ke, T));
Kg(4:6,4:6,:) = Kg(4:6,4:6,:) + bmm(skew(fe12(1:3,:)), skew(c1));
Kg(10:12,10:12,:) = Kg(10:12,10:12,:) + bmm(skew(fe12(7:9,:)), skew(c2));
if nargout > 3 && ~geo
    out.B = bmm(Bl, bmm(Ba, bmm(bt(Eb), T)));            % global node DOFs -> local deformations (7 x 12)
end
end

% ======================================================================== helpers (batched over the 3rd index)
function C = bmm(A, B)
C = zeros(size(A,1), size(B,2), size(A,3));
for k = 1:size(A,2), C = C + A(:,k,:).*B(k,:,:); end
end
function C = bt(A)
C = permute(A, [2 1 3]);
end
function C = mm(A, B)
C = bmm(A, B);
end
function C = mtm(A, B)
C = bmm(bt(A), B);
end
function y = mv(A, v)
[p, q, n] = size(A);  y = reshape(sum(A.*reshape(v,1,q,n),2), p, n);
end
function y = mtv(A, v)
[p, q, n] = size(A);  y = reshape(sum(A.*reshape(v,p,1,n),1), q, n);
end
function c = cr(a, b)
c = [a(2,:).*b(3,:) - a(3,:).*b(2,:); a(3,:).*b(1,:) - a(1,:).*b(3,:); a(1,:).*b(2,:) - a(2,:).*b(1,:)];
end
function S = skew(v)
n = size(v,2);  S = zeros(3,3,n);
S(1,2,:) = -v(3,:);  S(1,3,:) = v(2,:);  S(2,1,:) = v(3,:);  S(2,3,:) = -v(1,:);  S(3,1,:) = -v(2,:);  S(3,2,:) = v(1,:);
end
function th = logm3(R)
n = size(R,3);
v = 0.5*[reshape(R(3,2,:) - R(2,3,:),1,n); reshape(R(1,3,:) - R(3,1,:),1,n); reshape(R(2,1,:) - R(1,2,:),1,n)];
s = sqrt(sum(v.^2,1));  c = 0.5*(reshape(R(1,1,:) + R(2,2,:) + R(3,3,:),1,n) - 1);
a = atan2(s, c);  f = ones(1,n);  big = s > 1e-7;
f(big) = a(big)./s(big);  f(~big) = 1 + a(~big).^2/6;
th = v.*f;
end
function [Ti, Kh] = tsi(th, m)
% inverse of the tangent operator Ts(th) and the derivative of Ts^-T(th) m, times Ts^-1 (Battini & Pacoste 2002)
n = size(th,2);  a = sqrt(sum(th.^2,1));  eta = zeros(1,n);  mu = eta;
sm = a < 0.05;
eta(sm) = 1/12 + a(sm).^2/720 + a(sm).^4/30240;  mu(sm) = 1/360 + a(sm).^2/7560;
if any(~sm)
    b = a(~sm);  h = b/2;  c = h.*cot(h);
    eta(~sm) = (1 - c)./b.^2;
    dc = 0.5*cot(h) - 0.5*h./sin(h).^2;
    mu(~sm) = (-dc./b.^2 - 2*(1 - c)./b.^3)./b;
end
Th = skew(th);  Th2 = bmm(Th, Th);  I3 = repmat(eye(3),1,1,n);
e3 = reshape(eta,1,1,n);
Ti = I3 - 0.5*Th + e3.*Th2;
tm = reshape(sum(th.*m,1),1,1,n);
o = @(x,y) reshape(x,3,1,n).*reshape(y,1,3,n);
Th2m = reshape(sum(Th2.*reshape(m,1,3,n),2),3,n);
Kh = bmm(e3.*(o(th,m) - 2*o(m,th) + tm.*I3) + reshape(mu,1,1,n).*o(Th2m,th) - 0.5*skew(m), Ti);
end
