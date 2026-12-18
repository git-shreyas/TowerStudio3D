function m = ts_line(P)
%TS_LINE  Line-section model: P.line.ntow identical towers (ts_build) at spacing P.line.span along y, joined by the
%   wires attached at their arm tips / earthwire peak (m.attach of ts_build).
%   Wire ends (P.line.ends): 'anchor' (default) - each wire runs from a fixed anchor one span before the first tower
%   to an anchor one span after the last tower, through suspension insulators (pendulum bars of length Li) or clamped
%   to the tower (Li = 0);  'deadend' - the wires span only between the towers and are dead-ended at the first and
%   last tower (horizontal tension insulator strings of length Li along the line), so those towers carry the full
%   wire tension (needs 2 or more towers). Wires and insulators
%   are tension-only bars with exact kinematics (no bending stiffness), P.line.nseg bars per span.
%   Initial geometry: catenary with the stringing tension H and the bare-wire weight; the unstressed lengths follow
%   from it. Ice (P.line.ice, radial thickness in mm) adds mass only, so the iced sag and tension come out of the
%   gravity analysis (ts_line_gravity). The model has the fields of ts_build, so ts_static / ts_modal / ts_dynamic
%   apply unchanged. Extra fields: isline, ntow, wires (per wire run), sg (support group of fixed bar ends: tower k
%   or ntow+1 = anchors), gstart (bare-wire weight), ftower (first two frequencies of one tower), Mtow (tower mass
%   only), mspan (span reported next to the middle tower); wires(r).sbars / snodes = bars / inner nodes of each span.
Ln = P.line;  m1 = ts_build(P);  nT = max(1, round(Ln.ntow));
dead = strcmpi(ts_getf(Ln,'ends','anchor'), 'deadend');
if dead && nT < 2, error('ts_line:ends','Dead-ended wires need at least two towers.'); end
Di = ts_getf(Ln,'Di',[0.25 0.25]);  S = Ln.span;  ns = max(2, round(Ln.nseg));  g = 9.81;
nn1 = m1.nn;  nb1 = m1.nb;  nd1 = m1.ndof;
yk = ((1:nT) - (nT+1)/2)*S;                                % tower positions along the line (y)
if isempty(m1.attach), error('ts_line:wires','No wire attachments: set the wire type of the arms (column 13) or of the peak.'); end

% ---- towers (copies of the single-tower model)
X = zeros(nT*nn1,3);  conn = zeros(nT*nb1,2);  dofmap = zeros(nT*nn1,6);
for k = 1:nT
    X((k-1)*nn1+(1:nn1),:) = m1.X + [0 yk(k) 0];
    conn((k-1)*nb1+(1:nb1),:) = m1.conn + (k-1)*nn1;
    dm = m1.dofmap;  dm(dm > 0) = dm(dm > 0) + (k-1)*nd1;  dofmap((k-1)*nn1+(1:nn1),:) = dm;
end
bf = {'grp','face','pan','area','r','isj','L0','Nt','Nc','kj0','Fy0','gap','kbr','Vcap','Bcap','Tpre','Ntc','Ncc','Nu','An', ...
      'sec','rv','Lr','isang','tsec','b1','b2','bw','lam','au','av','isbeam','cdbar','shbar','layer','dr_oi','dr_oj','dr_A1','dr_A2','iscab'};
B = struct();
for i = 1:numel(bf), B.(bf{i}) = repmat(m1.(bf{i}), nT, 1); end
B.secname = repmat(m1.secname(:), nT, 1);
nd = nT*nd1;
M = repmat(m1.M - m1.Mwire, nT, 1);  kspr = repmat(m1.kspr, nT, 1);  sprq = repmat(m1.sprq, nT, 1);
dofq = repmat(m1.dofq, nT, 1);  dofnode = zeros(nd,1);  sgd = zeros(nd,1);
for k = 1:nT, dofnode((k-1)*nd1+(1:nd1)) = m1.dofnode + (k-1)*nn1;  sgd((k-1)*nd1+(1:nd1)) = k*(m1.sprq > 0); end

% ---- wires and insulators
W = struct('type',{},'name',{},'nodes',{},'bars',{},'ins',{},'att',{},'mid',{},'H',{},'d',{},'iced',{},'sbars',{},'snodes',{});
nx = size(X,1);  newX = zeros(0,3);  fixedNew = false(0,1);  wconn = zeros(0,2);  wL0 = zeros(0,1);  wEA = zeros(0,1);
wgrp = zeros(0,1);  wd = zeros(0,1);  wRTS = zeros(0,1);  wname = cell(0,1);
mnew = zeros(0,1);  mbare = zeros(0,1);                    % masses of the new nodes (total / bare for the first load stage)
mtow = zeros(nT*nn1,1);  mtowb = mtow;                      % wire / insulator mass lumped on tower nodes
tname = {'phase conductor','earthwire'};
    function id = addnode(p, fx)
        newX(end+1,:) = p;  fixedNew(end+1,1) = fx;  mnew(end+1,1) = 0;  mbare(end+1,1) = 0;  id = nx + size(newX,1);
    end
    function addmass(n, mt, mb)
        if n > nx, mnew(n-nx) = mnew(n-nx) + mt;  mbare(n-nx) = mbare(n-nx) + mb;
        else, mtow(n) = mtow(n) + mt;  mtowb(n) = mtowb(n) + mb; end
    end
    function p = pos(n)
        if n > nx, p = newX(n-nx,:); else, p = X(n,:); end
    end
for a = 1:numel(m1.attach)
    at = m1.attach(a);  ty = at.type;
    EA = Ln.A(ty)*1e-6*Ln.Ew(ty);  H = Ln.H(ty);  w = at.w;  d = at.d;  Li = Ln.Li(ty);  mi = Ln.mi(ty);  EAi = Ln.EAi(ty);
    ti = Ln.ice(ty)/1e3;  wice = Ln.rho_ice*pi*((d/2+ti)^2 - (d/2)^2)*g;
    if ~(EA > 0 && H > 0 && w > 0), error('ts_line:wire','Wire %d: area, modulus, tension and weight must be positive.', a); end
    pk = zeros(1,nT);  ins = zeros(1,nT);
    for k = 1:nT
        nt = (k-1)*nn1 + at.node;
        if Li > 0
            dv = [0 0 -Li];                                    % suspension string (hangs below the tip)
            if dead && k == 1, dv = [0 Li 0]; elseif dead && k == nT, dv = [0 -Li 0]; end   % dead-end string
            pk(k) = addnode(X(nt,:) + dv, false);
            wconn(end+1,:) = [nt pk(k)];  wL0(end+1,1) = Li;  wEA(end+1,1) = EAi;  wgrp(end+1,1) = 8; %#ok<AGROW>
            wd(end+1,1) = Di(ty);  wRTS(end+1,1) = Inf;  wname{end+1,1} = 'insulator';  ins(k) = numel(wL0); %#ok<AGROW>
            addmass(nt, mi/2, mi/2);  addmass(pk(k), mi/2, mi/2);
        else
            pk(k) = nt;
        end
    end
    za = pos(pk(1));
    if dead
        Q = pk;  qk = 1:nT;                                    % spans only between the towers
    else
        Q = [addnode([za(1) yk(1)-S za(3)], true), pk, addnode([za(1) yk(end)+S za(3)], true)];  qk = 2:nT+1;
    end
    nS = numel(Q) - 1;
    nodes = Q(1);  bars = zeros(1,0);  mid = zeros(1,nS);  slope = zeros(nS+1,2);  sbars = cell(1,nS);  snodes = cell(1,nS);
    for j = 1:nS
        XA = pos(Q(j));  XB = pos(Q(j+1));  ac = H/w;  ym = 0.5*(XA(2)+XB(2));
        zf = @(y) XA(3) + (XB(3)-XA(3))*(y-XA(2))/(XB(2)-XA(2)) + ac*(cosh((y-ym)/ac) - cosh((XA(2)-ym)/ac));
        seq = Q(j);
        for i = 1:ns-1
            y = XA(2) + i/ns*(XB(2)-XA(2));
            seq(end+1) = addnode([XA(1) + i/ns*(XB(1)-XA(1)), y, zf(y)], false); %#ok<AGROW>
        end
        seq(end+1) = Q(j+1); %#ok<AGROW>
        mid(j) = seq(round(ns/2)+1);  snodes{j} = seq(2:end-1);
        for i = 1:ns
            p1 = pos(seq(i));  p2 = pos(seq(i+1));  Lc = norm(p2-p1);  dy = abs(p2(2)-p1(2));
            T = H*Lc/dy;
            wconn(end+1,:) = [seq(i) seq(i+1)];  wL0(end+1,1) = Lc/(1 + T/EA);  wEA(end+1,1) = EA; %#ok<AGROW>
            wgrp(end+1,1) = 5 + ty;  wd(end+1,1) = d;  wRTS(end+1,1) = Ln.RTS(ty); %#ok<AGROW>
            wname{end+1,1} = sprintf('%s d%g', tname{ty}, 1e3*d); %#ok<AGROW>
            bars(end+1) = numel(wL0);  sbars{j}(end+1) = numel(wL0); %#ok<AGROW>
            addmass(seq(i),   (w+wice)/g*Lc/2, w/g*Lc/2);  addmass(seq(i+1), (w+wice)/g*Lc/2, w/g*Lc/2);
            if i == 1, slope(j,2) = abs(p2(3)-p1(3))/dy; end           % at the left end of span j
            if i == ns, slope(j+1,1) = abs(p2(3)-p1(3))/dy; end        % at the right end of span j
        end
        nodes = [nodes seq(2:end)]; %#ok<AGROW>
    end
    for k = 1:nT                                              % insulator unstressed length from its bare-state tension
        if ins(k) > 0
            nb_ = pk(k) - nx;  q = qk(k);
            if dead && (k == 1 || k == nT)
                Ti = H*sqrt(1 + max(slope(q,:))^2);              % dead-end string: along the wire
            else
                Ti = H*(slope(q,1) + slope(q,2)) + mbare(nb_)*g;  % suspension string: carries the weight span
            end
            wL0(ins(k)) = Li/(1 + Ti/EAi);
        end
    end
    W(end+1) = struct('type',ty,'name',tname{ty},'nodes',nodes,'bars',bars,'ins',ins,'att',pk,'mid',mid,'H',H,'d',d, ...
                      'iced',d + 2*ti,'sbars',{sbars},'snodes',{snodes}); %#ok<AGROW>
end
nw = numel(wL0);  wb = nT*nb1 + (1:nw);
for r = 1:numel(W)
    W(r).bars = W(r).bars + nT*nb1;  W(r).ins(W(r).ins > 0) = W(r).ins(W(r).ins > 0) + nT*nb1;
    for j = 1:numel(W(r).sbars), W(r).sbars{j} = W(r).sbars{j} + nT*nb1; end
end

% ---- assemble node / DOF data
Xall = [X; newX];  nn = size(Xall,1);  dofmap = [dofmap; zeros(size(newX,1),6)];
d = nd;  extra = zeros(0,1);
for i = 1:size(newX,1)
    if fixedNew(i), continue; end
    for q = 1:3, d = d+1;  dofmap(nx+i,q) = d;  extra(end+1,1) = q; end %#ok<AGROW>
end
nwd = d - nd;
Mtow = [M; zeros(nwd,1)];  M = [M; zeros(nwd,1)];  kspr = [kspr; zeros(nwd,1)];  sprq = [sprq; zeros(nwd,1)];  sgd = [sgd; zeros(nwd,1)];
dofq = [dofq; extra];  dofnode = [dofnode; zeros(nwd,1)];
gstart = zeros(d,1);
for i = 1:size(newX,1)
    for q = 1:3
        if dofmap(nx+i,q) > 0
            M(dofmap(nx+i,q)) = mnew(i);  dofnode(dofmap(nx+i,q)) = nx+i;
            if q == 3, gstart(dofmap(nx+i,q)) = -g*mbare(i); end
        end
    end
end
for n = 1:nx                                                  % wire / insulator mass carried by tower nodes
    if mtow(n) > 0
        for q = 1:3, if dofmap(n,q) > 0, M(dofmap(n,q)) = M(dofmap(n,q)) + mtow(n); end, end
        if dofmap(n,3) > 0, gstart(dofmap(n,3)) = gstart(dofmap(n,3)) - g*mtowb(n); end
    end
end
conn = [conn; wconn];  nb = size(conn,1);  iw = (nb-nw+1:nb).';
B.grp = [B.grp; wgrp];  B.face = [B.face; zeros(nw,1)];  B.pan = [B.pan; zeros(nw,1)];
B.area = [B.area; nan(nw,1)];  B.area(iw(wgrp ~= 8)) = wEA(wgrp ~= 8)./Ln.Ew(wgrp(wgrp ~= 8)-5).';
B.r = [B.r; nan(nw,1)];  B.isj = [B.isj; false(nw,1)];  B.L0 = [B.L0; wL0];
B.Nt = [B.Nt; Inf(nw,1)];  B.Nc = [B.Nc; Inf(nw,1)];  B.kj0 = [B.kj0; zeros(nw,1)];  B.Fy0 = [B.Fy0; zeros(nw,1)];
B.gap = [B.gap; zeros(nw,1)];  B.kbr = [B.kbr; zeros(nw,1)];  B.Vcap = [B.Vcap; Inf(nw,1)];  B.Bcap = [B.Bcap; Inf(nw,1)];
B.Tpre = [B.Tpre; zeros(nw,1)];  B.Ntc = [B.Ntc; wRTS];  B.Ncc = [B.Ncc; Inf(nw,1)];  B.Nu = [B.Nu; Inf(nw,1)];
B.An = [B.An; nan(nw,1)];  B.sec = [B.sec; zeros(nw,1)];  B.rv = [B.rv; nan(nw,1)];  B.Lr = [B.Lr; zeros(nw,1)];
B.isang = [B.isang; false(nw,1)];  B.tsec = [B.tsec; nan(nw,1)];  B.b1 = [B.b1; nan(nw,1)];  B.b2 = [B.b2; nan(nw,1)];
B.bw = [B.bw; wd];  B.lam = [B.lam; zeros(nw,1)];  B.au = [B.au; repmat([1 0 0],nw,1)];  B.av = [B.av; repmat([0 0 1],nw,1)];
B.isbeam = [B.isbeam; false(nw,1)];  B.cdbar = [B.cdbar; P.wind.Cdc*ones(nw,1)];  B.cdbar(iw(wgrp == 8)) = 1.2;
B.shbar = [B.shbar; ones(nw,1)];  B.layer = [B.layer; zeros(nw,1)];
B.dr_oi = [B.dr_oi; zeros(nw,3)];  B.dr_oj = [B.dr_oj; zeros(nw,3)];
B.dr_A1 = [B.dr_A1; repmat([1 0 0],nw,1)];  B.dr_A2 = [B.dr_A2; repmat([0 0 1],nw,1)];
B.iscab = [B.iscab; true(nw,1)];  B.secname = [B.secname; wname];
kb0 = [repmat(m1.kb0, nT, 1); wEA./wL0];
Xi = Xall(conn(:,1),:);  Xj = Xall(conn(:,2),:);
idx = ones(nb,6);  sg = zeros(nb,2);
for e = 1:nb
    for s = 1:2
        n = conn(e,s);
        for q = 1:3, if dofmap(n,q) > 0, idx(e,3*(s-1)+q) = dofmap(n,q)+1; end, end
        if all(dofmap(n,1:3) == 0)
            if n <= nT*nn1, sg(e,s) = ceil(n/nn1); else, sg(e,s) = nT+1; end
        end
    end
end
pad = @(K) blkdiag(kron(speye(nT), K), sparse(nwd,nwd));
Kbc = pad(m1.Kbc);  Kbb = pad(m1.Kbb);
KbRc = [repmat(m1.KbRc,1,nT) sparse(3,nwd)];  KbRb = [repmat(m1.KbRb,1,nT) sparse(3,nwd)];
bme = zeros(0,1);  bmd = zeros(0,12);
for k = 1:nT
    bme = [bme; m1.bm_e + (k-1)*nb1]; %#ok<AGROW>
    dd = m1.bm_dof;  dd(dd > 0) = dd(dd > 0) + (k-1)*nd1;  bmd = [bmd; dd]; %#ok<AGROW>
end
base = [];  tips = [];
for k = 1:nT
    base = [base; m1.base(:) + (k-1)*nn1]; %#ok<AGROW>
    tips = [tips; m1.tips(:) + (k-1)*nn1; m1.apex(:) + (k-1)*nn1]; %#ok<AGROW>
end
base = [base; nx + find(fixedNew)];
[~,K1] = ts_assemble(zeros(nd1,1), m1, ts_state0(m1));  Mo = ts_modal(m1, K1, 2);
mw1 = sum(m1.Mwire(m1.dofq == 1));
m = struct('P',P,'X',Xall,'nn',nn,'nl',m1.nl,'np',m1.np,'LV',m1.LV,'conn',conn,'grp',B.grp,'face',B.face,'pan',B.pan, ...
    'area',B.area,'r',B.r,'isj',B.isj,'L0',B.L0,'kb0',kb0,'kb',kb0,'Xi',Xi,'Xj',Xj,'idx',idx,'dofmap',dofmap,'ndof',d,'nb',nb, ...
    'M',M,'kspr',kspr,'sprq',sprq,'Nt',B.Nt,'Nc',B.Nc,'kj0',B.kj0,'kj',B.kj0,'Fy0',B.Fy0,'Fy',B.Fy0,'gap',B.gap,'kbr',B.kbr, ...
    'Vcap',B.Vcap,'Bcap',B.Bcap,'Tpre',B.Tpre,'hk',m1.hk,'alpha',m1.alpha,'nbw',m1.nbw,'eps_s',m1.eps_s,'sub',m1.sub, ...
    'dofq',dofq,'dofnode',dofnode,'Ntc',B.Ntc,'Ncc',B.Ncc,'Nu',B.Nu,'An',B.An,'sec',B.sec,'SL',m1.SL,'secname',{B.secname}, ...
    'rv',B.rv,'Lr',B.Lr,'isang',B.isang,'tsec',B.tsec,'b1',B.b1,'b2',B.b2,'bw',B.bw,'tips',tips,'xi',m1.xi, ...
    'steel_mass',nT*m1.steel_mass,'total_mass',nT*(m1.total_mass - mw1) + sum(mnew) + sum(mtow),'base',base,'lam',B.lam, ...
    'au',B.au,'av',B.av,'isbeam',B.isbeam,'nbeam',nT*m1.nbeam,'bm_e',bme,'bm_dof',bmd,'bm_BT',repmat(m1.bm_BT,[1 1 nT]), ...
    'bm_Iz',repmat(m1.bm_Iz,nT,1),'bm_Iy',repmat(m1.bm_Iy,nT,1),'bm_Jt',repmat(m1.bm_Jt,nT,1), ...
    'bm_Mcz',repmat(m1.bm_Mcz,nT,1),'bm_Mcy',repmat(m1.bm_Mcy,nT,1),'Kbc',Kbc,'Kbb',Kbb,'KbRc',KbRc,'KbRb',KbRb, ...
    'Kbend',Kbc+Kbb,'KbR',KbRc+KbRb,'bm_yc',repmat(m1.bm_yc,nT,1),'bm_zc',repmat(m1.bm_zc,nT,1), ...
    'apex',[],'attach',m1.attach,'Mwire',zeros(d,1),'topnode',(round((nT+1)/2)-1)*nn1 + m1.topnode, ...
    'isline',true,'iscab',B.iscab,'cdbar',B.cdbar,'shbar',B.shbar,'layer',B.layer, ...
    'dr_oi',B.dr_oi,'dr_oj',B.dr_oj,'dr_A1',B.dr_A1,'dr_A2',B.dr_A2, ...
    'ntow',nT,'span',S,'nn1',nn1,'nb1',nb1,'nd1',nd1,'nsg',nT+1,'sg',sg,'sgd',sgd,'KbR1',m1.KbR,'wires',W, ...
    'gstart',gstart,'ftower',Mo.f(1:2),'ytow',yk,'tower',m1,'mtower',(round((nT+1)/2)),'Mtow',Mtow, ...
    'ends',tern(dead,'deadend','anchor'),'mspan',tern(dead, max(1,round((nT+1)/2)-1), round((nT+1)/2)));
end

function v = tern(c, a, b)
if c, v = a; else, v = b; end
end
