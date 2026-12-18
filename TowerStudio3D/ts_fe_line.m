function [fe, fe1] = ts_fe_line(m, opt)
%TS_FE_LINE  Finite-element model of a line section: the towers of the bar line model m (ts_line) as full FE
%   towers (ts_fe_tower with options opt: co-rotational fibre beams, eccentric connections, X crossings, redundants,
%   bolt-slip connectors, imperfection), joined by the wires and insulators as exact tension-only trusses
%   (ts_fe_link), with the bar model's wire geometry (catenary at the stringing tension), unstressed lengths, axial
%   stiffness and masses (bare or iced as built by ts_line). Wire nodes carry translations only; anchors are fixed.
%   Joints: tower k keeps the joints of the single-tower FE model (offset by (k-1) times their number, then shifted
%   along the line), the wire nodes follow. fe.bmap(n) is the FE joint of bar-model node n, so the load vectors of
%   the bar line model map exactly (ts_fe_map). fe.tow (pieces): tower of every member piece; fe.wdof: wire DOFs;
%   fe1: the single-tower FE model (for drawing and for its member table). Initial state: the wires are prestressed
%   (unstressed lengths shorter than the geometry); solve the gravity state with ts_fe_line_gravity.
if nargin < 2, opt = struct(); end
if ~(isfield(m,'isline') && m.isline), error('ts_fe_line:model','Needs a line-section model (ts_line).'); end
fe1 = ts_fe_tower(m.tower, opt);
D1 = fe1.D;  nja = size(D1.X,1);  np1 = size(D1.conn,1);  nT = m.ntow;  nn1 = m.nn1;  nx = nT*nn1;
yk = m.ytow(:);  nw = m.nn - nx;                                  % wire / insulator / anchor nodes of the bar model
% ---- joints and node map
Xw = m.X(nx+1:end,:);
X = zeros(nT*nja + nw, 3);  bmap = zeros(m.nn,1);
for k = 1:nT
    X((k-1)*nja + (1:nja),:) = D1.X + [0 yk(k) 0];
    bmap((k-1)*nn1 + (1:nn1)) = (k-1)*nja + (1:nn1);
end
X(nT*nja + (1:nw),:) = Xw;  bmap(nx+1:end) = nT*nja + (1:nw);
nj = size(X,1);
% ---- members of every tower
rep = @(v) repmat(v, nT, 1);
off = kron((0:nT-1).'*nja, ones(np1,1));
D = D1;
D.X = X;  D.conn = rep(D1.conn) + off;  D.fib = rep(D1.fib(:));
for fld = {'a1','a2','oi','oj','bow','J','A','Ip'}
    v = D1.(fld{1});  if size(v,1) == np1, D.(fld{1}) = rep(v); end
end
if size(D1.tiej,1) > 0, D.tiej = cell2mat(arrayfun(@(k) D1.tiej + (k-1)*nja, (1:nT).', 'UniformOutput', false)); end
if size(D1.rtie,1) > 0, D.rtie = cell2mat(arrayfun(@(k) D1.rtie + (k-1)*nja, (1:nT).', 'UniformOutput', false)); end
if isfield(D1,'cn') && ~isempty(D1.cn) && ~isempty(D1.cn.J)
    c = D1.cn;  nc = numel(c.J);  oc = kron((0:nT-1).'*nja, ones(nc,1));
    D.cn = c;  D.cn.J = rep(c.J) + oc;  D.cn.E = rep(c.E) + oc;
    for fld = {'a0','kt','kj','Fy','gap','kbr','mem'}, D.cn.(fld{1}) = rep(c.(fld{1})); end
end
% ---- supports, masses
fix = false(nj,6);  kspr = zeros(nj,3);  mj = zeros(nj,1);
for k = 1:nT
    fix((k-1)*nja + (1:nja),:) = D1.fix;  kspr((k-1)*nja + (1:nja),:) = D1.kspr;
end
m1 = m.tower;  mat = m1.P.mat;
memm = accumarray(m1.conn(:), repmat(0.5*mat.cf*mat.rho*m1.area.*m1.L0, 2, 1), [nn1 1]);
for k = 1:nT                                                      % hardware, insulator and wire masses on tower joints
    for n = 1:nn1
        d = m.dofmap((k-1)*nn1 + n, 1);
        if d > 0, mj((k-1)*nja + n) = max(0, m.M(d) - memm(n)); else, mj((k-1)*nja + n) = D1.mj(n); end
    end
end
for i = 1:nw                                                      % wire and insulator nodes: translations only
    n = nT*nja + i;  d = m.dofmap(nx + i, 1);
    fix(n,4:6) = true;
    if d > 0, mj(n) = m.M(d); else, fix(n,1:3) = true; end
end
D.fix = fix;  D.kspr = kspr;  D.mj = mj;
% ---- wires and insulators: trusses
iw = find(m.iscab(:));
D.tr = struct('n1', bmap(m.conn(iw,1)), 'n2', bmap(m.conn(iw,2)), 'L0', m.L0(iw), 'EA', m.kb0(iw).*m.L0(iw), ...
              'tonly', true(numel(iw),1), 'bar', iw);
% ---- mesh (the towers keep their imperfect geometry)
X1 = fe1.X0;  nin = size(X1,1) - nja;
Xo = zeros(nj + nT*nin, 3);
Xo(1:nj,:) = X;
for k = 1:nT
    Xo((k-1)*nja + (1:nja),:) = X1(1:nja,:) + [0 yk(k) 0];
    Xo(nj + (k-1)*nin + (1:nin),:) = X1(nja+1:end,:) + [0 yk(k) 0];
end
fe = ts_fe_mesh(D, Xo);
fe.bmap = bmap;  fe.m = m;  fe.tow = kron((1:nT).', ones(np1,1));  fe.orig = rep(fe1.orig);
fe.nja1 = nja;  fe.np1 = np1;  fe.nj0 = nn1;  fe.isline = true;
I = fe1.info;  info = I;
for fld = fieldnames(I).'
    v = I.(fld{1});  if (isnumeric(v) || iscell(v) || islogical(v)) && size(v,1) == np1, info.(fld{1}) = rep(v); end
end
fe.info = info;
fe.wdof = unique(fe.dof(nT*nja + (1:nw), 1:3));  fe.wdof = fe.wdof(fe.wdof > 0);
end
