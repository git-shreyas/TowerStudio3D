function fe = ts_fe_mesh(D, Xover)
%TS_FE_MESH  Finite-element mesh of co-rotational fibre beams (ts_fe_elem) from a list of members.
%   D.X (nj x 3) joint coordinates, D.conn (nm x 2) end joints of every member, and per member (nm rows):
%     D.fib   {nm x 1} fibre tables [x y A] about the centroid in the section axes (ts_fe_fibres)
%     D.a1    (nm x 3) direction of the section x axis in space (D.a2 (nm x 3): of the section y axis)
%     D.E, D.G, D.fy, D.hk (hardening ratio Et/E after yield), D.J (torsion constant), D.A, D.Ip (polar
%     second moment, for rotary inertia), D.rho, D.cf (mass factor for bolts and plates)
%     D.nel   elements per member (scalar or nm x 1); D.spacing b in 0..1: node i at (1-b) i/n + b (1-cos(pi i/n))/2
%             (0 or 'uniform': equal elements; 1 or 'cos': short elements at the member ends, where plastic hinges
%             form; default 1)
%     D.oi, D.oj (nm x 3) rigid offsets from the end joints to the member's centroidal axis (default 0)
%     D.bow   (nm x 3) initial bow at mid-length (half sine wave along the member; default 0)
%     D.split (nm x 1) position (0..1) of an extra node along the member, e.g. the crossing of an X (0 = none)
%   D.fix (nj x 6) fixed DOFs of the joints (D.fixall (1 x 6): fixed at every node), D.kspr (nj x 3) translational springs, D.mj (nj x 1) extra masses
%   D.tie (k x 2) member pairs whose split nodes share their translations (bolt at the crossing of an X)
%   D.tiej (k x 2) joint pairs [master slave] that share their translations (rotations stay independent)
%   D.rtie (k x 2) joint pairs [master slave] that share their rotations (e.g. a bolted member end and its joint)
%   D.cn   connectors (bolted member ends, ts_fe_link): J, E (joint numbers), a0 (nc x 3, axis from the joint into
%          the member), kt (transverse stiffness), kj, Fy, gap, kbr (bolt-slip law, ts_fe_slip; nc x 1), alpha, nbw,
%          eps_s, sub (scalars)
%   D.tr   trusses (wires, insulators; ts_fe_link): n1, n2 (joint numbers), L0 (unstressed length), EA, tonly
%   Xover (optional, nn x 3): coordinates for all nodes (same numbering), e.g. to add an eigenmode imperfection.
%   Nodes 1..nj are the joints; the internal nodes of member k follow in order (fe.mem(k).nodes).
X = D.X;  nj = size(X,1);  conn = D.conn;  nm = size(conn,1);
col = @(v) reshape(v,[],1);
ex1 = @(v) col(v).*ones(nm,1);
nel = ex1(D.nel);
oi = zeros(nm,3);  oj = oi;  bow = oi;  split = zeros(nm,1);
if isfield(D,'oi') && ~isempty(D.oi), oi = D.oi; oj = D.oj; end
if isfield(D,'bow') && ~isempty(D.bow), bow = D.bow; end
if isfield(D,'split') && ~isempty(D.split), split = col(D.split); end
cosg = 1;                                                           % spacing: 0 uniform .. 1 cosine (short end elements)
if isfield(D,'spacing') && ~isempty(D.spacing)
    if ischar(D.spacing), cosg = double(strcmp(D.spacing,'cos')); else, cosg = D.spacing; end
end
% ---- nodes and elements
Xn = X;  nn = nj;  mem = struct('nodes',cell(nm,1),'els',[],'xi',[],'snode',0);
en1 = zeros(0,1);  en2 = en1;  emem = en1;  eo1 = zeros(0,3);  eo2 = eo1;
for k = 1:nm
    i = conn(k,1);  j = conn(k,2);  Pi = X(i,:) + oi(k,:);  Pj = X(j,:) + oj(k,:);
    s = split(k);
    if s > 0 && s < 1
        na = max(1, round(nel(k)*s));  nb = max(1, nel(k) - na);
        t = s + (1 - s)*spacing(nb, cosg);  xs = [s*spacing(na, cosg), t(2:end)];
    else
        na = 0;  xs = spacing(nel(k), cosg);
    end
    xin = xs(2:end-1).';  ni = numel(xin);
    Xn(nn+(1:ni),:) = Pi + (Pj - Pi).*xin + bow(k,:).*sin(pi*xin);
    nodes = [i, nn+(1:ni), j];  nn = nn + ni;
    ne0 = numel(en1);  m = numel(nodes) - 1;
    en1 = [en1; col(nodes(1:m))];  en2 = [en2; col(nodes(2:m+1))];  emem = [emem; k*ones(m,1)]; %#ok<AGROW>
    o1 = zeros(m,3);  o2 = o1;  o1(1,:) = oi(k,:);  o2(m,:) = oj(k,:);
    eo1 = [eo1; o1];  eo2 = [eo2; o2]; %#ok<AGROW>
    mem(k).nodes = nodes;  mem(k).els = ne0 + (1:m);  mem(k).xi = xs;
    if na > 0, mem(k).snode = nodes(na+1); end
end
if nargin > 1 && ~isempty(Xover), Xn = Xover; end
ne = numel(en1);
% ---- section axes of every member (orthonormal to the member axis)
Lm = sqrt(sum((X(conn(:,2),:) + oj - X(conn(:,1),:) - oi).^2, 2));
ax = (X(conn(:,2),:) + oj - X(conn(:,1),:) - oi)./Lm;
A1 = D.a1 - sum(D.a1.*ax,2).*ax;  A1 = A1./sqrt(sum(A1.^2,2));
A2 = cross(ax, A1, 2);  sg = sign(sum(A2.*D.a2,2));  sg(sg == 0) = 1;  A2 = A2.*sg;
% ---- element geometry
p1 = Xn(en1,:) + eo1;  p2 = Xn(en2,:) + eo2;  l0 = sqrt(sum((p2-p1).^2,2));
if any(l0 <= 0), error('ts_fe_mesh:len','Zero-length element.'); end
ex = (p2 - p1)./l0;
ey = A1(emem,:) - sum(A1(emem,:).*ex,2).*ex;  ey = ey./sqrt(sum(ey.^2,2));  ez = cross(ex, ey, 2);
E0 = reshape([ex ey ez].', 3, 3, ne);
nf = max(cellfun(@(f) size(f,1), D.fib(:)));
yf = zeros(nf,ne);  zf = yf;  af = yf;
for k = 1:nm
    F = D.fib{k};  e = mem(k).els;  n = size(F,1);
    s3 = F(:,1)*A1(k,:) + F(:,2)*A2(k,:);                 % fibre positions in space (n x 3)
    yf(1:n,e) = s3*ey(e,:).';  zf(1:n,e) = s3*ez(e,:).';  af(1:n,e) = repmat(F(:,3),1,numel(e));
end
Em = ex1(D.E);  hk = ex1(D.hk);  Gm = ex1(D.G);  Jm = ex1(D.J);  fym = ex1(D.fy);
row = @(v) reshape(v,1,[]);
el = struct('n1',en1,'n2',en2,'l0',row(l0),'E0',E0,'o1',eo1.','o2',eo2.','yf',yf,'zf',zf,'af',af, ...
    'E',row(Em(emem)),'G',row(Gm(emem)),'J',row(Jm(emem)),'fy',row(fym(emem)), ...
    'Hk',row(Em(emem).*hk(emem)./(1 - hk(emem))),'mem',emem);
% ---- degrees of freedom (all nodes carry 6; ties share translations)
fix = false(nn,6);  if isfield(D,'fix') && ~isempty(D.fix), fix(1:nj,:) = logical(D.fix); end
if isfield(D,'fixall') && ~isempty(D.fixall), fix(:, logical(D.fixall)) = true; end   % e.g. plane frames
master = (1:nn).';
if isfield(D,'tie') && ~isempty(D.tie)
    for r = 1:size(D.tie,1)
        a = mem(D.tie(r,1)).snode;  b = mem(D.tie(r,2)).snode;
        if a > 0 && b > 0, master(b) = a; end
    end
end
if isfield(D,'tiej') && ~isempty(D.tiej)                    % joint pairs sharing their translations
    for r = 1:size(D.tiej,1), master(D.tiej(r,2)) = D.tiej(r,1); end
end
rmaster = (1:nn).';
if isfield(D,'rtie') && ~isempty(D.rtie)                    % joint pairs sharing their rotations
    for r = 1:size(D.rtie,1), rmaster(D.rtie(r,2)) = D.rtie(r,1); end
end
dof = zeros(nn,6);  nd = 0;
for n = 1:nn
    for q = 1:6
        if fix(n,q), continue; end
        if q <= 3 && master(n) ~= n
            dof(n,q) = dof(master(n),q);  continue
        end
        if q >= 4 && rmaster(n) ~= n
            dof(n,q) = dof(rmaster(n),q);  continue
        end
        nd = nd + 1;  dof(n,q) = nd;
    end
end
dofnode = zeros(nd,1);  dofq = zeros(nd,1);
for n = nn:-1:1
    for q = 1:6, if dof(n,q) > 0, dofnode(dof(n,q)) = n; dofq(dof(n,q)) = q; end, end
end
kdof = zeros(nd,1);
if isfield(D,'kspr') && ~isempty(D.kspr)
    for q = 1:3
        ok = dof(1:nj,q) > 0 & D.kspr(:,q) > 0;  kdof(dof(ok,q)) = kdof(dof(ok,q)) + D.kspr(ok,q);
    end
end
% ---- lumped mass: translational and (isotropic) rotary
cf = ex1(D.cf);  rho = ex1(D.rho);  Am = ex1(D.A);  Ip = ex1(D.Ip);
me = (cf(emem).*rho(emem).*Am(emem)).*l0;  je = (cf(emem).*rho(emem).*Ip(emem)).*l0;
Mt = accumarray([en1; en2], 0.5*[me; me], [nn 1]);  Jr = accumarray([en1; en2], 0.5*[je; je], [nn 1]);
Mx = zeros(nn,1);  if isfield(D,'mj') && ~isempty(D.mj), Mx(1:nj) = D.mj(:); end
M = zeros(nd,1);
for n = 1:nn
    for q = 1:6
        d = dof(n,q);  if d == 0, continue; end
        if q <= 3, M(d) = M(d) + Mt(n) + Mx(n); else, M(d) = M(d) + Jr(n); end
    end
end
% ---- assembly pattern
edof = [dof(en1,:) dof(en2,:)].';                        % 12 x ne
[ii, jj] = ndgrid(1:12, 1:12);
I = edof(ii(:),:);  J = edof(jj(:),:);  msk = I > 0 & J > 0;
fe = struct('X0',Xn,'nn',nn,'nj',nj,'nm',nm,'ne',ne,'dof',dof,'ndof',nd,'dofnode',dofnode,'dofq',dofq, ...
    'el',el,'mem',mem,'Lm',Lm,'conn',conn,'edof',edof,'fmask',edof > 0,'kI',I(msk),'kJ',J(msk),'kmask',msk, ...
    'kdof',kdof,'M',M,'Mt',Mt + Mx,'Jr',Jr,'me',me,'A1',A1,'A2',A2,'master',master);
fe.cn = [];  fe.tr = [];
if isfield(D,'cn') && ~isempty(D.cn) && ~isempty(D.cn.J), fe.cn = D.cn; end
if isfield(D,'tr') && ~isempty(D.tr) && ~isempty(D.tr.n1), fe.tr = D.tr; end
fe.D = D;
end

function x = spacing(n, b)
x = (1 - b)*(0:n)/n + b*(1 - cos(pi*(0:n)/n))/2;
end
