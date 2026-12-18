function [f,K,stn,info] = ts_assemble(u,m,st)
%TS_ASSEMBLE  Nonlinear restoring force f(u), consistent tangent K (sparse) and trial internal state of the 3D tower
%   (space-truss axial part of every bar + linear bending / torsion of the beam-columns, m.Kbend).
%   Exact (large-displacement) bar elongation, so the tangent contains material + geometric (N/l) stiffness.
%   st = committed state at the start of the increment; stn = trial state at u (commit it only after convergence).
%   info: N (bar forces), delta (elongations), Rb = support reactions [x y z] (force of the ground on the tower;
%   +z under gravity, opposite to an applied lateral load: base shear = -Rb(1:2)); single tower: Rn (3 x legs) the
%   same per base node (+z compression, -z uplift); line model: Rg (3 x towers+1) per tower and at the wire anchors.
uf = [0; u(:)];  ux = uf(m.idx);
v  = m.Xj - m.Xi + ux(:,4:6) - ux(:,1:3);
l  = sqrt(sum(v.^2,2));  delta = l - m.L0;  nv = v./l;
nb = m.nb;  jj = m.isj;  cb = false(nb,1);  if isfield(m,'iscab'), cb = m.iscab; end
ee = ~jj & ~cb;
N = zeros(nb,1);  dN = zeros(nb,1);
stn = st;  stn.dl = delta;
trial = m.kb(ee).*(delta(ee) - st.dp(ee));
[Nb,kbt] = ts_clamp(trial, m.Nt(ee), m.Nc(ee), m.hk, m.kb(ee));
N(ee) = Nb;  dN(ee) = kbt;  stn.dp(ee) = st.dp(ee) + (trial-Nb)./m.kb(ee);
if any(cb)                                                  % wires / insulators: tension only (tiny slack stiffness)
    dc = delta(cb);  kc = m.kb(cb);  tn = dc > 0;
    N(cb) = kc.*dc.*(tn + 1e-6*~tn);  dN(cb) = kc.*(tn + 1e-6*~tn);
end
if any(jj)
    q = struct('kb',m.kb(jj),'kj',m.kj(jj),'Fy',m.Fy(jj),'gap',m.gap(jj),'kbr',m.kbr(jj),'Nt',m.Nt(jj),'Nc',m.Nc(jj));
    [Nj,dNj,dje,ze,dpe] = ts_joint_local(delta(jj),st.dl(jj),st.dj(jj),st.z(jj),st.dp(jj),q,m.hk,m.alpha,m.nbw,m.eps_s,m.sub);
    N(jj) = Nj;  dN(jj) = dNj;  stn.dj(jj) = dje;  stn.z(jj) = ze;  stn.dp(jj) = dpe;
end
g  = [-nv, nv];  fc = N.*g;
f  = accumarray(m.idx(:), fc(:), [m.ndof+1,1]);  f = f(2:end) + m.kspr.*u(:);
Nl = N./l;  rows = zeros(36*nb,1);  cols = rows;  vals = rows;  c = 0;
for a = 1:6
    for b = 1:6
        ia = mod(a-1,3)+1;  ib = mod(b-1,3)+1;
        Pm = double(ia==ib) - nv(:,ia).*nv(:,ib);
        sg = 1;  if (a<=3) ~= (b<=3), sg = -1; end
        rows(c+1:c+nb) = m.idx(:,a);  cols(c+1:c+nb) = m.idx(:,b);
        vals(c+1:c+nb) = dN.*g(:,a).*g(:,b) + sg*Nl.*Pm;  c = c+nb;
    end
end
K = sparse(rows,cols,vals,m.ndof+1,m.ndof+1);  K = K(2:end,2:end) + spdiags(m.kspr,0,m.ndof,m.ndof);
hasB = isfield(m,'Kbend') && nnz(m.Kbend) > 0;
if hasB, f = f + m.Kbend*u(:);  K = K + m.Kbend; end       % beam-column bending / torsion (linear, constant)
if nargout > 3
    fx = (m.idx == 1);  Rb = zeros(3,1);
    for q3 = 1:3
        cq = [q3 q3+3];  Rb(q3) = sum(sum(fc(:,cq).*fx(:,cq)));
        sq = (m.sprq == q3);  if any(sq), Rb(q3) = Rb(q3) - sum(m.kspr(sq).*u(sq)); end    % ground force on the tower: -k u
    end
    if hasB, Rb = Rb + m.KbR*u(:); end                          % shear of beam-columns at fixed base DOFs
    info = struct('N',N,'delta',delta,'Rb',Rb,'l',l);
    if isfield(m,'sg')                                      % line model: reactions per tower (and at the wire anchors)
        Rg = zeros(3,m.nsg);
        for s = 1:2
            sel = m.sg(:,s) > 0;
            for q3 = 1:3, Rg(q3,:) = Rg(q3,:) + accumarray(m.sg(sel,s), fc(sel,3*(s-1)+q3), [m.nsg 1]).'; end
        end
        for q3 = 1:3
            sq = (m.sprq == q3);  if any(sq), Rg(q3,:) = Rg(q3,:) - accumarray(m.sgd(sq), m.kspr(sq).*u(sq), [m.nsg 1]).'; end
        end
        if hasB, for k = 1:m.ntow, Rg(:,k) = Rg(:,k) + m.KbR1*u((k-1)*m.nd1 + (1:m.nd1)); end, end
        info.Rg = Rg;
    end
    if isfield(m,'baseidx') && ~(isfield(m,'isline') && m.isline)     % single tower: reaction of every base node (leg)
        nbs = nnz(m.baseidx);  Rn = zeros(3,nbs);
        for s = 1:2
            bi = m.baseidx(m.conn(:,s));
            for q3 = 1:3
                cq = 3*(s-1)+q3;  sel = bi > 0 & m.idx(:,cq) == 1;
                if any(sel), Rn(q3,:) = Rn(q3,:) + accumarray(bi(sel), fc(sel,cq), [nbs 1]).'; end
            end
        end
        sq = m.sprq > 0;
        if any(sq), Rn = Rn - accumarray([m.sprq(sq) m.baseidx(m.dofnode(sq))], m.kspr(sq).*u(sq), [3 nbs]); end
        if hasB && isfield(m,'KbRn'), Rn = Rn + reshape(m.KbRn*u(:), 3, nbs); end
        info.Rn = Rn;
    end
end
end
