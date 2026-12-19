function [f, K, stl, out] = ts_fe_link(fe, S, given)
%TS_FE_LINK  Forces and consistent tangent of the link elements of an FE model (ts_fe_mesh) at state S:
%   Connectors fe.cn (bolted member ends): joint node J and member-end node E at the same point, sharing their
%     rotations. The slip d = a'(x_E - x_J) along the member axis a = R_J a0 (a0: initial axis pointing from the
%     joint into the member; a turns with the joint) carries the bolt-slip law ts_fe_slip (friction stick-slip, then
%     hole bearing after the clearance), N(d); across the axis a stiff spring kt holds the member end on the joint:
%         internal force on E:  g = kt D + (N - kt d) a,  D = x_E - x_J   (on J: -g)
%         moment on the shared rotation:  (N - kt d) (a x D)
%     with the exact tangent in the spatial spins of the code (R <- exp(skew(dw)) R).
%   Trusses fe.tr (wires, insulators): exact large-displacement bars N = EA/L0 (l - L0), tension-only if fe.tr.tonly
%     (a slack bar keeps 1e-6 of its stiffness), as the cable bars of the bar model.
%   given (optional): struct with link axial forces cN (connectors) and tN (trusses): only the initial-stress
%   (geometric) stiffness is returned, f = 0 (linear buckling, ts_fe_buckle).
%   stl: trial connector state (cz, cd); out: cN, cd (slip), ck (tangent), ck0 (initial tangent), ca (axes, 3 x nc),
%   gc / mc (force on E, moment on the rotation, 3 x nc), tN, te (truss axes), tk (truss tangent), tl (lengths).
if nargin < 3, given = []; end
geo = ~isempty(given);
n = fe.ndof;  f = zeros(n,1);  rr = zeros(0,1);  cc = rr;  vv = rr;
stl = struct();  out = struct();
dof = fe.dof;
X = fe.X0 + S.U;
if isfield(fe,'cn') && ~isempty(fe.cn) && ~isempty(fe.cn.J)
    c = fe.cn;  nc = numel(c.J);  J = c.J;  E = c.E;
    D = (X(E,:) - X(J,:)).';                                % 3 x nc
    a = mv(S.R(:,:,J), c.a0.');                             % 3 x nc
    if geo
        d = zeros(1,nc);  N = given.cN(:).';  kN = zeros(1,nc);  kt = zeros(1,nc);  cf = N;
        D = zeros(3,nc);
    else
        d = sum(a.*D,1);
        [Nc, kc, z] = ts_fe_slip(d(:), S.st.cd, S.st.cz, c);
        N = Nc.';  kN = kc.';  kt = c.kt(:).';  cf = N - kt.*d;
        stl.cz = z;  stl.cd = d(:);
        [~, k0] = ts_fe_slip(1e-9*c.Fy./c.kj, zeros(nc,1), zeros(nc,1), c);
        out.cN = N(:);  out.cd = d(:);  out.ck = kN(:);  out.ck0 = k0;  out.ca = a;
    end
    axD = cr(a, D);
    g = kt.*D + cf.*a;  mc = cf.*axD;
    if ~geo
        out.gc = g;  out.mc = mc;
        iJ = dof(J,1:3).';  iE = dof(E,1:3).';  iw = dof(J,4:6).';
        f = f + acc(iE, g, n) - acc(iJ, g, n) + acc(iw, mc, n);
    end
    % blocks (3 x 3 x nc)
    I3 = repmat(eye(3),1,1,nc);
    aa = op(a, a);  ad = op(a, axD);  da = op(axD, a);  dd = op(axD, axD);  sa = skw(a);  aD = op(a, D);
    p = reshape(kN - kt,1,1,nc);  q = reshape(cf,1,1,nc);  t = reshape(kt,1,1,nc);  dr = reshape(d,1,1,nc);
    if geo
        KDD = zeros(3,3,nc);  KDw = -q.*sa;  KwD = q.*sa;  Kww = zeros(3,3,nc);
    else
        KDD = t.*I3 + p.*aa;  KDw = p.*ad - q.*sa;  KwD = p.*da + q.*sa;  Kww = p.*dd + q.*(aD - dr.*I3);
    end
    iJ = dof(J,1:3).';  iE = dof(E,1:3).';  iw = dof(J,4:6).';
    blk = {iE, iJ, KDD, -1; iE, iE, KDD, 1; iE, iw, KDw, 1; ...
           iJ, iJ, KDD, 1;  iJ, iE, KDD, -1; iJ, iw, KDw, -1; ...
           iw, iJ, KwD, -1; iw, iE, KwD, 1;  iw, iw, Kww, 1};
    for b = 1:size(blk,1)
        [r1, c1, v1] = trip(blk{b,1}, blk{b,2}, blk{b,4}*blk{b,3});
        rr = [rr; r1];  cc = [cc; c1];  vv = [vv; v1]; %#ok<AGROW>
    end
    if isfield(c,'kr') && ~geo                             % released end rotations (opt.endrot): rotational springs
        iwE = dof(E,4:6).';  Kth = zeros(3,3,nc);  mth = zeros(3,nc);
        for k = 1:nc
            Rr = S.R(:,:,E(k))*S.R(:,:,J(k)).';            % relative rotation, spatial
            th = 0.5*[Rr(3,2)-Rr(2,3); Rr(1,3)-Rr(3,1); Rr(2,1)-Rr(1,2)];
            ak = a(:,k);  Kk = c.kr(k)*(eye(3) - ak*ak.') + c.ktor(k)*(ak*ak.');
            Kth(:,:,k) = Kk;  mth(:,k) = Kk*th;
        end
        f = f + acc(iwE, mth, n) - acc(iw, mth, n);
        blk2 = {iwE, iwE, 1; iwE, iw, -1; iw, iwE, -1; iw, iw, 1};
        for b = 1:4
            [r1, c1, v1] = trip(blk2{b,1}, blk2{b,2}, blk2{b,3}*Kth);
            rr = [rr; r1];  cc = [cc; c1];  vv = [vv; v1]; %#ok<AGROW>
        end
    end
end
if isfield(fe,'tr') && ~isempty(fe.tr) && ~isempty(fe.tr.n1)
    tr = fe.tr;  nt = numel(tr.n1);  n1 = tr.n1;  n2 = tr.n2;
    v = (X(n2,:) - X(n1,:)).';  l = sqrt(sum(v.^2,1));  e = v./l;
    k = (tr.EA(:)./tr.L0(:)).';
    if geo
        N = given.tN(:).';  dNl = zeros(1,nt);
    else
        dl = l - tr.L0(:).';  ten = dl > 0 | ~tr.tonly(:).';
        sl = ten + 1e-6*~ten;  N = k.*dl.*sl;  dNl = k.*sl;
        out.tN = N(:);  out.te = e;  out.tk = dNl(:);  out.tl = l(:);
        g = N.*e;  i1 = dof(n1,1:3).';  i2 = dof(n2,1:3).';
        f = f + acc(i2, g, n) - acc(i1, g, n);
        out.gt = g;
    end
    ee = op(e, e);  I3 = repmat(eye(3),1,1,nt);
    Kt = reshape(dNl,1,1,nt).*ee + reshape(N./l,1,1,nt).*(I3 - ee);
    i1 = dof(n1,1:3).';  i2 = dof(n2,1:3).';
    blk = {i1, i1, 1; i1, i2, -1; i2, i1, -1; i2, i2, 1};
    for b = 1:4
        [r1, c1, v1] = trip(blk{b,1}, blk{b,2}, blk{b,3}*Kt);
        rr = [rr; r1];  cc = [cc; c1];  vv = [vv; v1]; %#ok<AGROW>
    end
end
K = sparse(rr, cc, vv, n, n);
end

% ---------------------------------------------------------------- helpers
function y = mv(R, x)
y = zeros(3, size(x,2));
for k = 1:3, y = y + reshape(R(:,k,:), 3, []).*x(k,:); end
end
function c = cr(a, b)
c = [a(2,:).*b(3,:) - a(3,:).*b(2,:); a(3,:).*b(1,:) - a(1,:).*b(3,:); a(1,:).*b(2,:) - a(2,:).*b(1,:)];
end
function P = op(a, b)
P = reshape(a,3,1,[]).*reshape(b,1,3,[]);
end
function S = skw(a)
n = size(a,2);  S = zeros(3,3,n);
S(1,2,:) = -a(3,:);  S(1,3,:) = a(2,:);  S(2,1,:) = a(3,:);  S(2,3,:) = -a(1,:);  S(3,1,:) = -a(2,:);  S(3,2,:) = a(1,:);
end
function v = acc(I, g, n)
ok = I > 0;  v = accumarray(I(ok), g(ok), [n 1]);
end
function [r, c, v] = trip(I, Jc, B)
% triplets of 3 x 3 blocks B(:,:,k) at rows I(:,k), columns Jc(:,k) (DOF 0 = fixed: dropped)
nb = size(B,3);
r = reshape(repmat(reshape(I,3,1,nb),1,3,1),[],1);
c = reshape(repmat(reshape(Jc,1,3,nb),3,1,1),[],1);
v = B(:);  ok = r > 0 & c > 0;  r = r(ok);  c = c(ok);  v = v(ok);
end
