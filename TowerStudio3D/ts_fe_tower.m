function [fe, info] = ts_fe_tower(m, opt)
%TS_FE_TOWER  Full finite-element model of the lattice tower: every member (legs, horizontals, diagonals, plan
%   bracing, cross-arms, earthwire peak) is a chain of co-rotational fibre-beam elements (ts_fe_elem) with
%     - the real angle section (fibres; elastic-plastic steel with hardening ratio opt.hk),
%     - the real orientation of the angle legs (as drawn: legs with the heel on the corner, bracing with the bolted
%       leg flat on the leg flange, outstanding leg into the tower),
%     - eccentric connections: the centroid of every angle is offset from the working point by rigid links
%       (bolt gauge line on the working line, angle on the inside of the leg flange), opt.ecc,
%     - X diagonals bolted at their crossing (common translations, independent rotations), opt.xbolt,
%     - redundant (secondary) members, opt.redundant: from the crossing of every X-braced face panel to the
%       mid-height of the two legs beside it and to the middle of the horizontal below it - the bracing the bar
%       model assumes when it takes K = 0.5 for legs and horizontals (P.mat.K; redundants are not drawn there).
%       Section opt.redsec (default L50x5); they are concentric and rigidly connected,
%     - an initial imperfection of amplitude L/opt.imp (opt.imp = 0: perfect geometry):
%       opt.impshape = 'bow' (default): a half sine over the full length of every member (through its crossing and
%       redundant joints, which move with it; both joints of a bolted crossing move together) along its weak
%       principal axis. With opt.bowdir = 'load' (default) each bow points the way that member already bends in a
%       first-order analysis of the perfect model under opt.pimp (default self-weight + wind), so that every bow
%       adds to the bending it will see (the unfavourable direction, member by member); 'out': away from the tower
%       axis. A lattice tower has many member buckling modes at nearly the same load, so one mode shape perturbs
%       only one of them; the bows perturb all members at once.
%       opt.impshape = 'mode': the shape of the first eigenvalue-buckling mode under opt.pimp (or opt.phi, given on
%       the DOFs of the perfect model), scaled so that the largest bow of any member (deviation from the chord of
%       its ends) is L/opt.imp, with sign opt.impsign (EN 1993-1-1 5.3.2(11); ts_fe_collapse runs both signs),
%     - joints: members continuous through their end nodes, except the bolted ends (bolted member groups of
%       P.bolt.table, as in the bar model), opt.slip: 'both' (default) a bolt-slip connector at both ends of every
%       bolted member (its own bolt group at each end); 'one': at the first end only (one joint per member, as the
%       bar model); 'none': rigid. The connector (ts_fe_link) has the bar model's law (ts_fe_slip): friction
%       stick-slip at the slip load, then hole bearing after the clearance; rotations stay rigid.
%     - opt.endrot: 'rigid' (default) the bolted member end shares the rotations of its joint; 'pinned' it has its
%       own rotations, held to the joint by a stiff torsional spring about the member axis and by opt.kr (default
%       10 N m/rad, practically pinned) about the two bending axes; a number gives that kr (semi-rigid). With
%       opt.slip = 'none' and a released end, the end is joined to its joint by a connector that never slips.
%   Joints 1..m.nn keep the numbers of the bar model m (ts_build), so its load vectors map exactly (ts_fe_map);
%   new joints (crossings, redundant ends) follow. A line-section model gives the FE model of its middle tower.
%   opt.nel (6) elements per member (per piece between joints), opt.hk (P.mat.hk), opt.fy (P.mat.fy),
%   opt.spacing (1: cosine, short elements at the member ends).
%   fe.orig (pieces x 1): bar-model member of every piece (0 = redundant); fe.info: per piece section, group,
%   length, axes, offsets (used for drawing and the result tables).
if nargin < 2, opt = struct(); end
if isfield(m,'isline') && m.isline, m = m.tower; end
P = m.P;  mat = P.mat;
o = struct('nel',6,'ecc',true,'xbolt',true,'redundant',true,'redsec','L50x5','imp',1000,'impshape','bow', ...
           'bowdir','load','impsign',1,'pimp',[],'phi',[],'hk',mat.hk,'fy',mat.fy,'spacing',1,'slip','both','endrot','rigid','kr',10);
f = fieldnames(opt);  for i = 1:numel(f), o.(f{i}) = opt.(f{i}); end
nb = m.nb;  nj0 = m.nn;  X = m.X;  conn = m.conn;
Xi = X(conn(:,1),:);  Xj = X(conn(:,2),:);
% ---------------- angle axes, centroid offsets, weak directions of the bar-model members
A1 = m.au;  A2 = m.av;
if isfield(m,'dr_A1'), A1 = m.dr_A1;  A2 = m.dr_A2; end
oi = zeros(nb,3);  oj = oi;  dmin = zeros(nb,3);  cg = oi;
for e = 1:nb
    S = m.SL(m.sec(e));
    if S.isangle
        cg(e,:) = S.xg*A1(e,:) + S.yg*A2(e,:);              % centroid from the heel
        if o.ecc, oi(e,:) = m.dr_oi(e,:) + cg(e,:);  oj(e,:) = m.dr_oj(e,:) + cg(e,:); end
        [Q, Lm] = eig([S.Juu S.Juv; S.Juv S.Jvv]);  [~, k] = min(diag(Lm));
        dmin(e,:) = Q(1,k)*A1(e,:) + Q(2,k)*A2(e,:);
    else
        dmin(e,:) = A1(e,:);
    end
end
ax = (Xj - Xi)./m.L0;
dperp = dmin - sum(dmin.*ax,2).*ax;  dperp = dperp./max(sqrt(sum(dperp.^2,2)), eps);
out = 0.5*(Xi + Xj);  out(:,3) = 0;  if isfield(m,'axis0'), out(:,1:2) = out(:,1:2) - m.axis0(1:2); end
sg = sign(sum(dperp.*out,2));  sg(sg == 0) = 1;  dperp = dperp.*sg;
% ---------------- X crossings (working lines that intersect away from the ends)
xc = zeros(0,4);                                        % [member i, member j, s_i, s_j]
if o.xbolt || o.redundant
    cand = find(m.grp ~= 1);  lo = min(Xi, Xj) - 1e-6;  hi = max(Xi, Xj) + 1e-6;  used = false(nb,1);
    for a = 1:numel(cand)
        i = cand(a);
        for b = a+1:numel(cand)
            j = cand(b);
            if used(i) || used(j) || any(conn(i,1) == conn(j,:)) || any(conn(i,2) == conn(j,:)), continue; end
            if any(lo(i,:) > hi(j,:)) || any(lo(j,:) > hi(i,:)), continue; end
            r = Xj(i,:) - Xi(i,:);  s = Xj(j,:) - Xi(j,:);  Am = [r(:) -s(:)];
            if rcond(Am.'*Am) < 1e-10, continue; end
            x = Am \ (Xi(j,:) - Xi(i,:)).';
            gap = norm(Xi(i,:) + x(1)*r - Xi(j,:) - x(2)*s);
            if all(x > 0.05 & x < 0.95) && gap < 1e-6*max(norm(r), norm(s))
                xc(end+1,:) = [i j x(1) x(2)];  used([i j]) = true; %#ok<AGROW>
            end
        end
    end
end
% ---------------- split points: {member, s} -> joint, and new joints
Xa = X;  spl = cell(nb,1);                                % rows [s joint]
tiej = zeros(0,2);  red = zeros(0,2);                     % redundant members [joint joint]
for c = 1:size(xc,1)
    i = xc(c,1);  j = xc(c,2);
    [ji, Xa, spl] = addsplit(Xa, spl, Xi, Xj, i, xc(c,3));
    if o.xbolt, [jj, Xa, spl] = addsplit(Xa, spl, Xi, Xj, j, xc(c,4));  tiej(end+1,:) = [ji jj]; end %#ok<AGROW>
    if ~o.redundant, continue; end
    ends = [conn(i,:) conn(j,:)];  zc = Xa(ji,3);
    for e = find(m.grp == 1).'                             % legs beside this X: both end joints among its corners
        if all(ismember(conn(e,:), ends))
            z = X(conn(e,:),3);  s = (zc - z(1))/(z(2) - z(1));
            if s > 0.05 && s < 0.95, [jl, Xa, spl] = addsplit(Xa, spl, Xi, Xj, e, s);  red(end+1,:) = [jl ji]; end %#ok<AGROW>
        end
    end
    zl = min(X(ends,3));                                   % the horizontal at the bottom of this X
    for e = find(m.grp == 2).'
        if all(ismember(conn(e,:), ends)) && all(abs(X(conn(e,:),3) - zl) < 1e-6)
            [jh, Xa, spl] = addsplit(Xa, spl, Xi, Xj, e, 0.5);  red(end+1,:) = [jh ji]; %#ok<AGROW>
        end
    end
end
% ---------------- pieces between joints
pc = zeros(0,5);                                           % [joint a, joint b, original member, s0, s1]
for e = 1:nb
    r = sortrows([0 conn(e,1); spl{e}; 1 conn(e,2)], 1);
    for k = 1:size(r,1)-1, pc(end+1,:) = [r(k,2) r(k+1,2) e r(k,1) r(k+1,1)]; end %#ok<AGROW>
end
% ---------------- bolted member ends: the member starts at its own joint E (at the joint J), joined to J by a
% bolt-slip connector along the member (ts_fe_link), rotations shared
cnJ = zeros(0,1);  cnE = cnJ;  cna = zeros(0,3);  cnm = cnJ;
if isnumeric(o.endrot), o.kr = o.endrot;  o.endrot = 'pinned'; end
release = ~strcmp(o.endrot, 'rigid');  noslip = strcmp(o.slip, 'none');
if noslip && release, o.slip = 'both'; end
if ~strcmp(o.slip, 'none')
    for k = 1:size(pc,1)
        e = pc(k,3);
        if ~m.isj(e), continue; end
        if pc(k,4) == 0                                    % end i: axis from the joint into the member
            Xa(end+1,:) = Xa(pc(k,1),:); %#ok<AGROW>
            cnJ(end+1,1) = pc(k,1);  cnE(end+1,1) = size(Xa,1);  cna(end+1,:) = ax(e,:);  cnm(end+1,1) = e; %#ok<AGROW>
            pc(k,1) = size(Xa,1);
        end
        if pc(k,5) == 1 && strcmp(o.slip, 'both')          % end j
            Xa(end+1,:) = Xa(pc(k,2),:); %#ok<AGROW>
            cnJ(end+1,1) = pc(k,2);  cnE(end+1,1) = size(Xa,1);  cna(end+1,:) = -ax(e,:);  cnm(end+1,1) = e; %#ok<AGROW>
            pc(k,2) = size(Xa,1);
        end
    end
end
cnx = struct('J',cnJ,'E',cnE,'a0',cna,'kt',10*max(m.kj(cnm), m.kbr(cnm)),'kj',m.kj(cnm),'Fy',m.Fy(cnm), ...
            'gap',m.gap(cnm),'kbr',m.kbr(cnm),'alpha',m.alpha,'nbw',m.nbw,'eps_s',m.eps_s,'sub',m.sub,'mem',cnm);
rtie = [cnJ cnE];
if release
    rtie = zeros(0,2);  nc0 = numel(cnJ);
    cnx.kr = o.kr*ones(nc0,1);  cnx.ktor = 1e9*ones(nc0,1);           % bending: kr; torsion: stiff
    if noslip                                              % rigid joints: a connector that sticks at a high stiffness
        cnx.kj = 1e10*ones(nc0,1);  cnx.kbr = cnx.kj;  cnx.Fy = 1e12*ones(nc0,1);  cnx.kt = 1e11*ones(nc0,1);
        o.slip = 'none';
    end
end
nja = size(Xa,1);
npc = size(pc,1);  nr = size(red,1);  np = npc + nr;
orig = [pc(:,3); zeros(nr,1)];  eo = max(orig, 1);
s0 = [pc(:,4); zeros(nr,1)];  s1 = [pc(:,5); ones(nr,1)];
cn = [pc(:,1:2); red];
% properties of every piece (redundants: section opt.redsec, concentric, axes from their direction)
SR = ts_section(o.redsec);
pA1 = A1(eo,:);  pA2 = A2(eo,:);  pdp = dperp(eo,:);  pcg = cg(eo,:);
grp = m.grp(eo);  secs = m.SL(m.sec(eo));  secname = m.secname(eo);
poi = oi(eo,:).*(1 - s0) + oj(eo,:).*s0;  poj = oi(eo,:).*(1 - s1) + oj(eo,:).*s1;
isr = (1:np).' > npc;
if nr > 0
    d = Xa(red(:,2),:) - Xa(red(:,1),:);  d = d./sqrt(sum(d.^2,2));
    a1 = cross3(d, repmat([0 0 1], nr, 1));  bad = sqrt(sum(a1.^2,2)) < 1e-6;  a1(bad,:) = repmat([1 0 0], nnz(bad), 1);
    a1 = a1./sqrt(sum(a1.^2,2));  a2 = cross3(d, a1);
    pA1(isr,:) = a1;  pA2(isr,:) = a2;  pdp(isr,:) = a1;  pcg(isr,:) = 0;  poi(isr,:) = 0;  poj(isr,:) = 0;
    grp(isr) = 0;  secs(isr) = SR;  secname(isr) = {SR.name};
end
Lp = sqrt(sum((Xa(cn(:,2),:) + poj - Xa(cn(:,1),:) - poi).^2, 2));
fibs = cell(np,1);  key = {};  fk = {};
for k = 1:np
    nmk = secs(k).name;  ix = find(strcmp(key, nmk), 1);
    if isempty(ix), key{end+1} = nmk;  fk{end+1} = ts_fe_fibres(secs(k));  ix = numel(key); end %#ok<AGROW>
    fibs{k} = fk{ix};
end
% ---------------- supports, springs, extra (hardware and wire) masses: on the original joints
fix = false(nja,6);  kspr = zeros(nja,3);
rotfix = true;  if isfield(P.found,'rotfix'), rotfix = logical(P.found.rotfix); end
brot = repmat(rotfix, numel(m.base), 1);  if isfield(m,'baserot'), brot = m.baserot; end   % fixed / pinned supports
for ib = 1:numel(m.base)
    n = m.base(ib);
    for q = 1:3
        k = P.found.kh;  if q == 3, k = P.found.kv; end
        if isinf(k), fix(n,q) = true; else, kspr(n,q) = k; end
    end
    if brot(ib), fix(n,4:6) = true; end
end
memm = accumarray(conn(:), repmat(0.5*mat.cf*mat.rho*m.area.*m.L0, 2, 1), [nj0 1]);
mj = zeros(nja,1);
for n = 1:nj0
    d = m.dofmap(n,3);  if d > 0, mj(n) = max(0, m.M(d) - memm(n)); end
end
% ---------------- mesh (perfect, or with member bows), then the mode-shaped imperfection
bow = zeros(np,3);  A = [secs.A].';  Ip = [secs.Juu].' + [secs.Jvv].';  Jt = [secs.Jt].';
D = struct('X', Xa, 'conn', cn, 'fib', {fibs}, 'a1', pA1, 'a2', pA2, 'E', mat.E, 'G', mat.E/2.6, 'fy', o.fy, ...
    'hk', o.hk, 'J', Jt, 'A', A, 'Ip', Ip, 'rho', mat.rho, 'cf', mat.cf, 'nel', o.nel, 'oi', poi, 'oj', poj, ...
    'bow', bow, 'tiej', tiej, 'fix', fix, 'kspr', kspr, 'mj', mj, 'spacing', o.spacing, 'rtie', rtie, 'cn', cnx);
fe = ts_fe_mesh(D);
scale = NaN;  lamimp = NaN;  nflip = 0;
if o.imp > 0 && strcmp(o.impshape,'bow')
    % a half sine over the full length of every bar-model member (through its crossing and redundant joints) and
    % of every redundant, amplitude L/opt.imp along the weak axis; joints of the bar model stay in place
    fe.orig = orig;  fe.m = m;
    sgm = ones(nb,1);  sgr = ones(nr,1);
    sm = cell(np,1);                                       % member coordinate s of the nodes of every piece
    for k = 1:np, sm{k} = s0(k) + fe.mem(k).xi(:)*(s1(k) - s0(k)); end
    if strcmp(o.bowdir,'load')
        % each bow points the way its member already bends in a first-order analysis of the perfect model under
        % opt.pimp: the projection of the deflection relative to the member chord on the half-sine bow
        pimp = o.pimp;  if isempty(pimp), L = ts_loads(m);  pimp = L.pg + L.pw; end
        [~, K0] = ts_fe_asm(fe, ts_fe_state(fe));  u = K0 \ ts_fe_map(fe, m, pimp);
        ut = zeros(fe.nn,3);
        for q = 1:3, dq = fe.dof(:,q);  ok = dq > 0;  ut(ok,q) = u(dq(ok)); end
        prm = zeros(nb,1);  prr = zeros(nr,1);
        for k = 1:np
            nd = fe.mem(k).nodes;  sk = sm{k};
            if k <= npc
                e = orig(k);  ua = ut(conn(e,1),:);  ub = ut(conn(e,2),:);
                dv = ut(nd,:) - ((1 - sk).*ua + sk.*ub);
                prm(e) = prm(e) + sum((dv*dperp(e,:).').*sin(pi*sk));
            else
                dv = ut(nd,:) - ((1 - sk).*ut(nd(1),:) + sk.*ut(nd(end),:));
                prr(k-npc) = sum((dv*pdp(k,:).').*sin(pi*sk));
            end
        end
        sgm(prm < -1e-12*m.L0) = -1;  sgr(prr < -1e-12*Lp(npc+1:end)) = -1;
    end
    bm = sgm.*dperp.*m.L0/o.imp;                            % bow vector of every bar-model member
    br = sgr.*pdp(npc+1:end,:).*Lp(npc+1:end)/o.imp;        % and of every redundant
    dJ = zeros(nja,3);                                     % displacement of the joints split into members
    for e = 1:nb
        r = spl{e};
        for i = 1:size(r,1), dJ(r(i,2),:) = bm(e,:)*sin(pi*r(i,1)); end
    end
    for i = 1:size(tiej,1)                                 % bolted crossings: both joints move together
        a = mean(dJ(tiej(i,:),:), 1);  dJ(tiej(i,1),:) = a;  dJ(tiej(i,2),:) = a;
    end
    dn = zeros(fe.nn,3);  dn(1:nja,:) = dJ;
    for k = 1:np
        nd = fe.mem(k).nodes;  sk = sm{k};  xi = fe.mem(k).xi(:);
        if k <= npc, b = bm(orig(k),:);  sh = sin(pi*sk) - ((1 - xi)*sin(pi*s0(k)) + xi*sin(pi*s1(k)));
        else, b = br(k-npc,:);  sh = sin(pi*xi); end
        dn(nd(2:end-1),:) = (1 - xi(2:end-1)).*dJ(nd(1),:) + xi(2:end-1).*dJ(nd(end),:) + sh(2:end-1).*b;
    end
    nflip = nnz(sgm < 0) + nnz(sgr < 0);
    fe = ts_fe_mesh(D, fe.X0 + dn);
end
if o.imp > 0 && strcmp(o.impshape,'mode')
    if isempty(o.phi)
        pimp = o.pimp;  if isempty(pimp), L = ts_loads(m);  pimp = L.pg + L.pw; end
        fe.orig = orig;  fe.m = m;
        B = ts_fe_buckle(fe, ts_fe_map(fe, m, pimp), 1);  phi = B.phi(:,1);  lamimp = B.lam(1);
    else
        phi = o.phi;                                        % shape given on the DOFs of this (perfect) model
    end
    ph = zeros(fe.nn,3);
    for q = 1:3, dq = fe.dof(:,q);  ok = dq > 0;  ph(ok,q) = phi(dq(ok)); end
    rb = 0;
    for k = 1:np                                           % largest bow of a piece in the mode, relative to its length
        nd = fe.mem(k).nodes;  xi = fe.mem(k).xi(:);
        dv = ph(nd,:) - ((1 - xi).*ph(nd(1),:) + xi.*ph(nd(end),:));
        rb = max(rb, max(sqrt(sum(dv.^2,2)))/Lp(k));
    end
    scale = o.impsign/(o.imp*rb);
    fe = ts_fe_mesh(D, fe.X0 + scale*ph);
end
fe.orig = orig;  fe.m = m;  fe.nj0 = nj0;
info = struct('sec', {secname}, 'grp', grp, 'L', Lp, 'oi', poi, 'oj', poj, 'A1', pA1, 'A2', pA2, 'cg', pcg, ...
    'b1', [secs.b1].', 'b2', [secs.b2].', 't', [secs.t].', 'area', A, 'bw', max([secs.b1].', [secs.b2].'), ...
    'cross', xc, 'tie', tiej, 'nred', nr, 'imp_scale', scale, 'imp_lam', lamimp, 'bow_flipped', nflip, 'opt', o, ...
    'ncn', numel(cnJ), 'cnmem', cnm);
info.bw(isnan(info.bw)) = sqrt(5*A(isnan(info.bw)));
fe.info = info;
end

function [jn, Xa, spl] = addsplit(Xa, spl, Xi, Xj, e, s)
% joint at position s (0..1) along the working line of member e (an existing one if already there)
r = spl{e};
if ~isempty(r)
    k = find(abs(r(:,1) - s) < 1e-6, 1);
    if ~isempty(k), jn = r(k,2);  return; end
end
Xa(end+1,:) = Xi(e,:) + s*(Xj(e,:) - Xi(e,:));  jn = size(Xa,1);
spl{e} = [r; s jn];
end

function c = cross3(a, b)
c = [a(:,2).*b(:,3) - a(:,3).*b(:,2), a(:,3).*b(:,1) - a(:,1).*b(:,3), a(:,1).*b(:,2) - a(:,2).*b(:,1)];
end
