function m = ts_build(P)
%TS_BUILD  Compile a project specification (ts_default_spec) into the 3D space-truss model.
%   Corners per level: A(-,-) B(+,-) C(+,+) D(-,+); node number = 4*(level-1)+corner; cross-arm tips follow.
%   Every bar has an exact (large-displacement) axial formulation; bars of bolted groups carry a bolt-slip joint in
%   series (ts_joint_local); all bars carry yield / buckling caps (bilinear). Bars of the groups flagged in
%   P.mat.beam (default: legs) are beam-columns: their nodes get rotational DOFs and the bars add linear bending
%   and torsion stiffness about the principal axes of the angle (ts_beam_matrix). The other bars are pin-ended.
%   DOF map: dofmap(node, 1:6) = [ux uy uz rx ry rz] global DOF numbers (0 = fixed or not present).
%   Optional earthwire peak (P.cap.h > 0): four cap legs from the top corners to an apex node (wire attachment); with
%   P.cap.np > 1 panels the peak gets intermediate rings (P.cap.ring) and X bracing (P.cap.brace) in its faces.
%   Cross-arms: P.arms(:,14) segments per arm (1 = four chords to the tip; > 1 = braced truss with struts and Z
%   diagonals in its four faces, section P.armsec(:,3)). Plan bracing section per level: P.lev.planS (empty = P.sec.planS).
%   Section overrides P.sec.over = {group panel face bars section} rows (0 / '' = any), applied in order.
%   Wire attachments (m.attach): arm tips with P.arms(:,13) = 1 (phase conductor) or 2 (earthwire), and the apex.
%   Drawing placement (m.dr_*): bracing bolted on the inside of the leg flanges at the bolt gauge line, second
%   diagonal of an X stacked on the first, plan bracing inside the leg corner (the analysis uses the working lines).
%   Free-form model (STAAD-style member table, P.geom.on = true; see ts_geom): joints, members [i j group], sections,
%   design groups, unbraced-length factors and bolts per member, supports (fixed / pinned) and attachments (wires,
%   hardware) as given; the tower levels (corners for drawing offsets and the panel wind method) are P.geom.levels,
%   or found from the leg joints (levels with one leg joint in each quadrant). Same model struct as the generated
%   tower, so every analysis runs on it. Without P.geom (or P.geom.on = false) the tower is generated as above.
%   m.dg (nb x 1 cell): design group of every member (generated tower: the table entry its section comes from).
mat = fillmat(P.mat);
ff = isfield(P,'geom') && isstruct(P.geom) && ~isempty(P.geom) && logical(ts_getf(P.geom,'on',false));
SL = struct('name',{},'isangle',{},'A',{},'rv',{},'rx',{},'ry',{},'b1',{},'b2',{},'t',{},'wt',{},'xg',{},'yg',{}, ...
            'Juu',{},'Jvv',{},'Juv',{},'Jt',{},'pts',{});  SN = {};
    function id = sid(spec)
        if iscell(spec), spec = spec{1}; end
        sx = ts_section(spec, mat.rk);
        id = find(strcmp(SN, sx.name), 1);
        if isempty(id), SL(end+1) = sx;  SN{end+1} = sx.name;  id = numel(SL); end
    end
    function id = addn(pt)                                 % extra nodes (braced arms, peak rings)
        X(end+1,:) = pt;  id = size(X,1);
    end
ra = zeros(0,3);                                           % arm rows: [row arm role (1 top chord, 2 bottom chord, 3 bracing)]
if ff
    % ---- free-form model: joints and members as given (ts_geom)
    Gm = ts_geom('fill', P.geom);
    X = Gm.nodes;  nn0 = size(X,1);  mm = Gm.mem;  nb0 = size(mm,1);
    if nn0 < 2 || nb0 < 1, error('ts_build:geom','The member table needs at least two joints and one member.'); end
    bad = find(any(mm(:,1:2) < 1 | mm(:,1:2) > nn0 | mm(:,1:2) ~= round(mm(:,1:2)), 2) | mm(:,1) == mm(:,2), 1);
    if ~isempty(bad), error('ts_build:geom','Member %d: joints must be two different numbers from 1 to %d.', bad, nn0); end
    bad = find(~ismember(mm(:,3), 1:5), 1);
    if ~isempty(bad), error('ts_build:geom','Member %d: group must be 1 to 5 (leg, horizontal, diagonal, plan, arm).', bad); end
    Lm = sqrt(sum((X(mm(:,2),:) - X(mm(:,1),:)).^2, 2));  bad = find(Lm < 1e-6, 1);
    if ~isempty(bad), error('ts_build:geom','Member %d has zero length (joints %d and %d coincide).', bad, mm(bad,1), mm(bad,2)); end
    if isempty(Gm.sup), error('ts_build:geom','No supports: give at least one supported joint.'); end
    rows = zeros(nb0,7);
    for e = 1:nb0, rows(e,:) = [mm(e,1) mm(e,2) mm(e,3) 0 0 sid(Gm.sec{e}) 0]; end
    legn = unique(reshape(mm(mm(:,3) == 1,1:2), [], 1));
    if isempty(legn), axis0 = [mean(X(:,1:2),1) 0]; else, axis0 = [mean(X(legn,1:2),1) 0]; end
    [cornid, LV] = findLevels(X, legn, axis0, Gm.levels);
    if size(cornid,1) < 2, cornid = zeros(0,4);  LV = [min(X(:,3)) max(X(:,3))]; end
    nl = numel(LV);  np = nl - 1;
    [rows(:,4), rows(:,5), rows(:,7)] = freeAttr(X, rows, LV, axis0);
    base = Gm.sup(:,1);  baserot = Gm.sup(:,2) == 1;
    if ~isempty(cornid), topnode = cornid(end,3); else, [~, topnode] = max(X(:,3)); end
    apex = [];  tips = Gm.att(:,1);  tipT = Gm.att(:,7);  Kmem = Gm.K;  nbolt = Gm.nbolt;
    att = struct('node',{},'type',{},'d',{},'w',{},'Lw',{},'Lv',{},'arm',{},'T',{});  hw = zeros(0,2);
    for a = 1:size(Gm.att,1)
        r = Gm.att(a,:);  hw(end+1,:) = [r(1) r(8)]; %#ok<AGROW>
        if r(2) > 0, att(end+1) = struct('node',r(1),'type',r(2),'d',r(3)/1e3,'w',r(4),'Lw',r(5),'Lv',r(6), ...
                                         'arm',-a,'T',r(7)); end %#ok<AGROW>
    end
    dgl = Gm.dg(:);  GN = {'LEG','HOR','DIA','PLAN'};
    for e = 1:nb0
        if ~isempty(dgl{e}), continue; end
        g = rows(e,3);  p = rows(e,5);
        if g == 5, dgl{e} = ['ARM-' SN{rows(e,6)}];
        elseif p >= 1 && p <= np, dgl{e} = sprintf('%s-%d', GN{g}, p);
        elseif p > np, dgl{e} = ['PEAK-' GN{g}];
        else, dgl{e} = ['EXT-' GN{g}]; end
    end
    dga = cellfun(@(s) {['geom:' s]}, dgl, 'UniformOutput', false);
else
    LV = P.lev.z(:).';  nl = numel(LV);  np = nl-1;
    hx = P.lev.hx(:).';  hy = P.lev.hy(:).';
    if nl < 2 || numel(hx) ~= nl || numel(hy) ~= nl, error('ts_build:lev','Level table inconsistent.'); end
    if any(diff(LV) <= 0) || any(hx <= 0) || any(hy <= 0), error('ts_build:lev','Level heights must increase; half-widths must be positive.'); end
    nArm = size(P.arms,1);
    if size(P.arms,2) >= 13, wire = P.arms(:,13); else, wire = double(P.arms(:,8) > 0 & P.arms(:,9) > 0); end
    cap = struct('h',0);  if isfield(P,'cap') && ~isempty(P.cap), cap = P.cap; end
    hasCap = isfield(cap,'h') && cap.h > 0;
    capnp = 1;  if hasCap, capnp = max(1, round(ts_getf(cap,'np',1))); end
    if size(P.arms,2) >= 14, aseg = max(1, round(P.arms(:,14))); aseg(isnan(aseg)) = 1; else, aseg = ones(nArm,1); end
    % ---- section library for this model (angle designations or plain areas)
    if isfield(P.pan,'legS'), legS = P.pan.legS; horS = P.pan.horS; diaS = P.pan.diaS; else
        legS = num2cell(P.pan.legA); horS = num2cell(P.pan.horA); diaS = num2cell(P.pan.diaA); end
    if isfield(P.sec,'planS'), planS = P.sec.planS; else, planS = P.sec.planA; end
    planL = repmat({planS}, 1, nl);
    if isfield(P.lev,'planS')
        for l = 1:min(nl, numel(P.lev.planS)), if ~isempty(P.lev.planS{l}), planL{l} = P.lev.planS{l}; end, end
    end
    if any([numel(P.pan.brace) numel(legS) numel(horS) numel(diaS)] ~= np), error('ts_build:pan','Panel tables need %d entries.',np); end
    armS = cell(nArm,3);
    for t = 1:nArm
        if isfield(P,'armsec') && size(P.armsec,1) >= t && ~isempty(P.armsec{t,1}), armS(t,1:2) = P.armsec(t,1:2);
        else, armS(t,1:2) = {P.arms(t,5), P.arms(t,6)}; end
        armS{t,3} = armS{t,2};                                 % arm bracing: own section, else the bottom chord's
        if isfield(P,'armsec') && size(P.armsec,1) >= t && size(P.armsec,2) >= 3 && ~isempty(P.armsec{t,3}), armS{t,3} = P.armsec{t,3}; end
    end
    X = zeros(4*nl+nArm+hasCap,3);
    for l = 1:nl
        X(4*(l-1)+(1:4),:) = [-hx(l) -hy(l) LV(l); hx(l) -hy(l) LV(l); hx(l) hy(l) LV(l); -hx(l) hy(l) LV(l)];
    end
    tid = 4*nl+(1:nArm).';
    for t = 1:nArm, X(tid(t),:) = [P.arms(t,1) 0 P.arms(t,2)]; end
    apex = [];  if hasCap, apex = 4*nl+nArm+1;  X(apex,:) = [0 0 LV(nl)+cap.h]; end
    c = @(l,k) 4*(l-1)+k;
    rows = zeros(0,7);                                         % [i j group face panel section_id layer]
    for p = 1:np
        for k = 1:4, rows(end+1,:) = [c(p,k) c(p+1,k) 1 0 p sid(legS(p)) 0]; end %#ok<AGROW>
    end
    for l = 2:nl
        if P.lev.horiz(l) ~= 0
            for k = 1:4, rows(end+1,:) = [c(l,k) c(l,mod(k,4)+1) 2 k l-1 sid(horS(l-1)) 0]; end %#ok<AGROW>
        end
    end
    for p = 1:np
        b = P.pan.brace(p);
        for k = 1:4
            k2 = mod(k,4)+1;
            if b == 1
                rows(end+1,:) = [c(p,k)  c(p+1,k2) 3 k p sid(diaS(p)) 0]; %#ok<AGROW>
                rows(end+1,:) = [c(p,k2) c(p+1,k)  3 k p sid(diaS(p)) 1]; %#ok<AGROW>
            elseif b == 2
                if mod(p+k,2) == 0, rows(end+1,:) = [c(p,k)  c(p+1,k2) 3 k p sid(diaS(p)) 0]; %#ok<AGROW>
                else,               rows(end+1,:) = [c(p,k2) c(p+1,k)  3 k p sid(diaS(p)) 0]; end %#ok<AGROW>
            end
        end
    end
    for l = 2:nl
        if P.lev.plan(l) ~= 0
            rows(end+1,:) = [c(l,1) c(l,3) 4 0 l-1 sid(planL{l}) 0]; %#ok<AGROW>
            rows(end+1,:) = [c(l,2) c(l,4) 4 0 l-1 sid(planL{l}) 1]; %#ok<AGROW>
        end
    end
    for t = 1:nArm
        [~,lt] = min(abs(LV-P.arms(t,3)));  [~,lb] = min(abs(LV-P.arms(t,4)));
        if P.arms(t,1) < 0, ks = [1 4]; else, ks = [2 3]; end
        ns = aseg(t);
        if ns == 1
            for k = ks
                rows(end+1,:) = [c(lt,k) tid(t) 5 0 0 sid(armS(t,1)) 0];  ra(end+1,:) = [size(rows,1) t 1]; %#ok<AGROW>
                rows(end+1,:) = [c(lb,k) tid(t) 5 0 0 sid(armS(t,2)) 0];  ra(end+1,:) = [size(rows,1) t 2]; %#ok<AGROW>
            end
            continue
        end
        % braced arm: chords split at ns-1 stations; struts at the stations and Z diagonals in the four faces
        st1 = sid(armS(t,1));  st2 = sid(armS(t,2));  st3 = sid(armS(t,3));  flat = (lt == lb);
        Tn = tid(t);  A = zeros(2,ns);  Bn = zeros(2,ns);           % station nodes (station 0 = body corner, column 1)
        for i = 1:2
            A(i,1) = c(lt,ks(i));  Bn(i,1) = c(lb,ks(i));
            for j = 1:ns-1
                A(i,j+1) = addn(X(A(i,1),:) + j/ns*(X(Tn,:) - X(A(i,1),:)));
                if ~flat, Bn(i,j+1) = addn(X(Bn(i,1),:) + j/ns*(X(Tn,:) - X(Bn(i,1),:))); end
            end
        end
        for i = 1:2
            ch = [A(i,:) Tn];  for j = 1:ns, rows(end+1,:) = [ch(j) ch(j+1) 5 0 0 st1 0];  ra(end+1,:) = [size(rows,1) t 1]; end %#ok<AGROW>
            if ~flat, ch = [Bn(i,:) Tn];  for j = 1:ns, rows(end+1,:) = [ch(j) ch(j+1) 5 0 0 st2 0];  ra(end+1,:) = [size(rows,1) t 2]; end, end %#ok<AGROW>
        end
        for j = 2:ns                                           % struts at stations 1..ns-1
            rows(end+1,:) = [A(1,j) A(2,j) 5 0 0 st3 0];  ra(end+1,:) = [size(rows,1) t 3]; %#ok<AGROW>
            if ~flat
                rows(end+1,:) = [Bn(1,j) Bn(2,j) 5 0 0 st3 0];  ra(end+1,:) = [size(rows,1) t 3]; %#ok<AGROW>
                for i = 1:2, rows(end+1,:) = [A(i,j) Bn(i,j) 5 0 0 st3 0];  ra(end+1,:) = [size(rows,1) t 3]; end %#ok<AGROW>
            end
        end
        for j = 1:ns-1                                         % Z diagonals in the segments before the tip triangle
            o = mod(j,2) + 1;  q = 3 - o;                      % alternate direction from segment to segment
            rows(end+1,:) = [A(o,j) A(q,j+1) 5 0 0 st3 0];  ra(end+1,:) = [size(rows,1) t 3]; %#ok<AGROW>
            if ~flat
                rows(end+1,:) = [Bn(o,j) Bn(q,j+1) 5 0 0 st3 0];  ra(end+1,:) = [size(rows,1) t 3]; %#ok<AGROW>
                for i = 1:2, rows(end+1,:) = [A(i,j) Bn(i,j+1) 5 0 0 st3 0];  ra(end+1,:) = [size(rows,1) t 3]; end %#ok<AGROW>
            end
        end
    end
    if hasCap                                                  % earthwire peak: legs to the apex, optional rings / bracing
        scl = sid(cap.sec);  scr = sid(ts_getf(cap,'ring',cap.sec));  scb = sid(ts_getf(cap,'brace',cap.sec));
        cn = zeros(capnp+1,4);  cn(1,:) = c(nl,1:4);
        for j = 1:capnp-1
            f = j/capnp;
            for k = 1:4, cn(j+1,k) = addn([(1-f)*X(c(nl,k),1:2) LV(nl) + f*cap.h]); end
        end
        for j = 1:capnp
            for k = 1:4
                if j < capnp, rows(end+1,:) = [cn(j,k) cn(j+1,k) 1 0 np+j scl 0]; %#ok<AGROW>
                else,         rows(end+1,:) = [cn(j,k) apex 1 0 np+j scl 0]; end %#ok<AGROW>
            end
        end
        for j = 2:capnp
            for k = 1:4
                k2 = mod(k,4) + 1;
                rows(end+1,:) = [cn(j,k) cn(j,k2) 2 k np+j-1 scr 0]; %#ok<AGROW>
                rows(end+1,:) = [cn(j-1,k)  cn(j,k2) 3 k np+j-1 scb 0]; %#ok<AGROW>
                rows(end+1,:) = [cn(j-1,k2) cn(j,k)  3 k np+j-1 scb 1]; %#ok<AGROW>
            end
        end
    end
    % ---- section overrides (rows: group panel face bars section; 0 or '' = any), later rows win
    ovr = zeros(size(rows,1),1);
    if isfield(P.sec,'over') && ~isempty(P.sec.over)
        ov = P.sec.over;
        for r = 1:size(ov,1)
            if isempty(ov{r,5}), continue; end
            sel = true(size(rows,1),1);
            if ov{r,1} > 0, sel = sel & rows(:,3) == ov{r,1}; end
            if ov{r,2} > 0, sel = sel & rows(:,5) == ov{r,2}; end
            if ov{r,3} > 0, sel = sel & rows(:,4) == ov{r,3}; end
            bl = barlist(ov{r,4});
            if ~isempty(bl), sel = sel & ismember((1:size(rows,1)).', bl); end
            if any(sel), rows(sel,6) = sid(ov{r,5});  ovr(sel) = r; end
        end
    end
    % ---- supports, corners, attachments, hardware and design groups of the generated tower
    base = find(X(:,3) <= LV(1)+1e-9 & (1:size(X,1)).' <= 4*nl);
    rotfix = true;  if isfield(P.found,'rotfix'), rotfix = logical(P.found.rotfix); end
    baserot = repmat(rotfix, numel(base), 1);
    cornid = reshape(1:4*nl, 4, nl).';  topnode = 4*(nl-1)+3;  axis0 = [0 0 0];
    tips = tid;  tipT = zeros(nArm,1);  if size(P.arms,2) >= 12, tipT = P.arms(:,12); end
    Kmem = nan(size(rows,1),1);  nbolt = Kmem;
    att = struct('node',{},'type',{},'d',{},'w',{},'Lw',{},'Lv',{},'arm',{},'T',{});  hw = zeros(0,2);
    for t = 1:nArm
        hw(end+1,:) = [tid(t) P.arms(t,7)]; %#ok<AGROW>
        if wire(t) > 0, att(end+1) = struct('node',tid(t),'type',wire(t),'d',P.arms(t,8)/1e3,'w',P.arms(t,9), ...
                                            'Lw',P.arms(t,10),'Lv',P.arms(t,11),'arm',t,'T',P.arms(t,12)); end %#ok<AGROW>
    end
    if hasCap
        hw(end+1,:) = [apex cap.mass];
        if cap.wire > 0, att(end+1) = struct('node',apex,'type',cap.wire,'d',cap.d/1e3,'w',cap.w,'Lw',cap.Lw,'Lv',cap.Lv, ...
                                             'arm',0,'T',ts_getf(cap,'T',0)); end
    end
    [dgl, dga] = paramGroups(P, rows, ra, ovr, np, armS);
end
nb = size(rows,1);  nn = size(X,1);
conn = rows(:,1:2);  grp = rows(:,3);  face = rows(:,4);  pan = rows(:,5);  sec = rows(:,6);  layer = rows(:,7);
area = [SL(sec).A].';  rv = [SL(sec).rv].';  wt = [SL(sec).wt].';  isang = [SL(sec).isangle].';
tsec = [SL(sec).t].';  b1 = [SL(sec).b1].';  b2 = [SL(sec).b2].';
bw = sqrt(5*area);  bw(isang) = max(b1(isang), b2(isang));          % projected width for wind
bolted = P.bolt.table(grp,1) ~= 0;  bolted(nbolt == 0) = false;  bolted(nbolt > 0) = true;   % per member: 0 = not bolted
Xi = X(conn(:,1),:);  Xj = X(conn(:,2),:);  L0 = sqrt(sum((Xj-Xi).^2,2));
E = mat.E;  kb0 = E*area./L0;

% ---- capacities: yield in tension; compression from the angle rules (ASCE 10 style) or AISC E3
Kf = mat.K(:);  Kb = Kf(grp);  km = ~isnan(Kmem);  Kb(km) = Kmem(km);  Lub = Kb.*L0;  r_g = rv;
[Fa, lam, Lr] = ts_compression(Lub, rv, wt, grp == 1, mat.ecc(grp), mat.restr(grp), mat.fy, E, mat.rule);
Nt = mat.fy*area;  Nc = Fa.*area;
Ntc = Nt;  Ncc = Nc;                                       % design-check capacities (always finite)
if ~mat.buckling, Nc = Nt; end
if ~mat.plastic, Nt = Inf(nb,1); Nc = Inf(nb,1); end

% ---- bolt-group parameters
kj0 = zeros(nb,1); Fy0 = zeros(nb,1); gap = zeros(nb,1); kbr = zeros(nb,1); Vcap = Inf(nb,1); Bcap = Inf(nb,1); Tpre = zeros(nb,1);
nbu = nan(nb,1);                                           % bolts per end of every bolted member
for g = 1:5
    selg = (grp == g) & bolted;
    if ~any(selg), continue; end
    nbv = nbolt(selg);  nbv(isnan(nbv)) = P.bolt.table(g,4);  vals = unique(nbv);
    for iv = 1:numel(vals)                                 % members of the group with their own bolt count
        sel = selg;  sel(selg) = (nbv == vals(iv));
        brow = P.bolt.table(g,:);  brow(4) = vals(iv);  nbu(sel) = vals(iv);
        B = ts_bolt_props(brow, P.bolt);
        kj0(sel) = B.kj; Fy0(sel) = B.Fy; gap(sel) = B.gap; kbr(sel) = B.kbr; Vcap(sel) = B.Fv; Tpre(sel) = B.preload;
        tp = P.bolt.table(g,9)/1e3;  te = tsec(sel);  te(isnan(te)) = tp;
        Bcap(sel) = B.Fb*min(tp,te)/tp;                    % hole bearing in the thinner of gusset plate and angle
    end
end
% net section of bolted angles (one hole across the section, hole = d + clearance)
An = area;
for g = 1:5
    sel = (grp == g) & bolted & isang;
    if any(sel), d0 = (P.bolt.table(g,2) + P.bolt.table(g,8))/1e3;  An(sel) = area(sel) - d0*tsec(sel); end
end
Nu = 0.9*An*mat.fu;                                        % net-section rupture (EN 1993-1-1 eq. 6.7, no partial factor)

% ---- angle-leg directions of every bar (undeformed geometry) and beam-column flags
[au, av] = legAxes(X - axis0, conn, grp, face);
isbeam = reshape(mat.beam(grp) ~= 0, [], 1);
hasrot = false(nn,1);  hasrot(conn(isbeam,1)) = true;  hasrot(conn(isbeam,2)) = true;

% ---- supports / degrees of freedom
kh = P.found.kh;  kv = P.found.kv;  base = base(:);
dofmap = zeros(nn,6);  kspr = zeros(0,1);  sprq = zeros(0,1);  d = 0;
for n = 1:nn
    ibs = find(base == n, 1);  isb = ~isempty(ibs);
    for q = 1:6
        if q > 3 && ~hasrot(n), continue; end
        kk = 0;
        if q <= 3
            if isb, kk = kh; if q == 3, kk = kv; end, end
            if isb && isinf(kk), continue; end
        elseif isb && baserot(ibs)
            continue
        end
        d = d+1;  dofmap(n,q) = d;
        if isb && q <= 3, kspr(d,1) = kk; sprq(d,1) = q; else, kspr(d,1) = 0; sprq(d,1) = 0; end
    end
end
dofq = zeros(d,1);  dofnode = zeros(d,1);
for n = 1:nn
    for q = 1:6, if dofmap(n,q) > 0, dofq(dofmap(n,q)) = q;  dofnode(dofmap(n,q)) = n; end, end
end
idx = ones(nb,6);
for e = 1:nb
    for s = 1:2
        nd = conn(e,s);
        for q = 1:3
            if dofmap(nd,q) > 0, idx(e,3*(s-1)+q) = dofmap(nd,q)+1; end
        end
    end
end

% ---- mass (members lumped x connection factor, plus cross-arm hardware and conductor weight);
%      rotary inertia of beam-column nodes: polar inertia of the section, rho (Iu + Iv) L / 2 per end, on all three axes
mn = zeros(nn,1);  Jn = zeros(nn,1);
for e = 1:nb
    me = mat.cf*mat.rho*area(e)*L0(e);
    mn(conn(e,1)) = mn(conn(e,1)) + 0.5*me;  mn(conn(e,2)) = mn(conn(e,2)) + 0.5*me;
    if isbeam(e), sb = SL(sec(e));  Jn(conn(e,:)) = Jn(conn(e,:)) + mat.cf*mat.rho*(sb.Juu + sb.Jvv)*L0(e)/2; end
end
steel = sum(mn);
for k = 1:size(hw,1), mn(hw(k,1)) = mn(hw(k,1)) + hw(k,2); end   % hardware (arm tips, peak, attachments)
AP = ts_appur('num', P);  appm = 0;                        % antennas, mounts and platforms (P.appur), at the level corners
for r = 1:size(AP,1)
    mr = AP(r,2)*AP(r,3);  if mr == 0, continue; end
    [nda, wa] = ts_appur('spread', X, cornid, axis0, AP(r,1), false);
    for j = 1:numel(nda), mn(nda(j)) = mn(nda(j)) + wa(j)*mr; end
    appm = appm + mr;
end
mw = zeros(nn,1);                                         % lumped wire weight (single-tower model only)
for a = 1:numel(att), mw(att(a).node) = mw(att(a).node) + att(a).w*att(a).Lv/9.81; end
mn = mn + mw;
M = zeros(d,1);  Mw = zeros(d,1);
for n = 1:nn
    for q = 1:6
        if dofmap(n,q) > 0
            if q <= 3, M(dofmap(n,q)) = mn(n);  Mw(dofmap(n,q)) = mw(n); else, M(dofmap(n,q)) = Jn(n); end
        end
    end
end

% ---- beam-column bending / torsion stiffness (constant), split into un-bolted and bolted bars (for ts_apply_theta)
Gs = E/(2*(1+0.3));  ib = find(isbeam);  nbm = numel(ib);
bdof = zeros(nbm,12);  BT = zeros(12,12,nbm);  Izb = zeros(nbm,1);  Iyb = Izb;  Jtb = Izb;  Mcz = Izb;  Mcy = Izb;
yc = zeros(nbm,6);  zc = yc;      % section corners in the principal axes (for stresses)
KI = cell(nbm,3);  RI = cell(nbm,4);  baseidx = zeros(nn,1);  baseidx(base) = 1:numel(base);
loc = [1 2 3 7 8 9];  qq = [1 2 3 1 2 3];  side = [1 1 1 2 2 2];
for k = 1:nbm
    e = ib(k);  sb = SL(sec(e));
    [Q,Lm] = eig([sb.Juu sb.Juv; sb.Juv sb.Jvv]);  [lam2,o] = sort(diag(Lm),'descend');  Q = Q(:,o);
    ey = Q(1,1)*au(e,:) + Q(2,1)*av(e,:);
    [Kg, B] = ts_beam_matrix(Xi(e,:), Xj(e,:), ey, E, Gs, lam2(1), lam2(2), sb.Jt);
    gi = [dofmap(conn(e,1),:) dofmap(conn(e,2),:)];
    bdof(k,:) = gi;  BT(:,:,k) = B;  Izb(k) = lam2(1);  Iyb(k) = lam2(2);  Jtb(k) = sb.Jt;
    Mcz(k) = mat.fy*lam2(1)/max(abs(sb.pts*Q(:,1)));  Mcy(k) = mat.fy*lam2(2)/max(abs(sb.pts*Q(:,2)));
    ex = (Xj(e,:)-Xi(e,:))/L0(e);  e3 = ey - (ey*ex.')*ex;  e3 = e3/norm(e3);  p3 = sb.pts(:,1)*au(e,:) + sb.pts(:,2)*av(e,:);
    yc(k,:) = (p3*e3.').';  zc(k,:) = (p3*cross(ex,e3).').';
    fr = find(gi > 0);  [aa,bb] = ndgrid(fr,fr);
    KI(k,:) = {reshape(gi(aa(:)),[],1), reshape(gi(bb(:)),[],1), Kg(sub2ind([12 12],aa(:),bb(:)))};
    rr = zeros(0,1);  cc = rr;  vv = rr;  rn = rr;
    for a = 1:6
        nd = conn(e,side(a));
        if gi(loc(a)) == 0 && any(base == nd)
            rr = [rr; qq(a)*ones(numel(fr),1)];  cc = [cc; reshape(gi(fr),[],1)];  vv = [vv; reshape(Kg(loc(a),fr),[],1)]; %#ok<AGROW>
            rn = [rn; (3*(baseidx(nd)-1) + qq(a))*ones(numel(fr),1)]; %#ok<AGROW>
        end
    end
    RI(k,:) = {rr, cc, vv, rn};
end
[Kbc, Kbb, KbRc, KbRb] = deal(sparse(d,d), sparse(d,d), sparse(3,d), sparse(3,d));  KbRn = sparse(3*numel(base), d);
if nbm > 0
    bo = bolted(ib);
    Kbc = sparse(vertcat(KI{~bo,1}), vertcat(KI{~bo,2}), vertcat(KI{~bo,3}), d, d);
    Kbb = sparse(vertcat(KI{bo,1}),  vertcat(KI{bo,2}),  vertcat(KI{bo,3}),  d, d);
    KbRc = sparse(vertcat(RI{~bo,1}), vertcat(RI{~bo,2}), vertcat(RI{~bo,3}), 3, d);
    KbRb = sparse(vertcat(RI{bo,1}),  vertcat(RI{bo,2}),  vertcat(RI{bo,3}),  3, d);
    KbRn = sparse(vertcat(RI{:,4}), vertcat(RI{:,2}), vertcat(RI{:,3}), 3*numel(base), d);   % per base node (leg reactions)
end

m = struct('P',P,'X',X,'nn',nn,'nl',nl,'np',np,'LV',LV,'conn',conn,'grp',grp,'face',face,'pan',pan,'area',area,'r',r_g, ...
    'isj',bolted,'L0',L0,'kb0',kb0,'kb',kb0,'Xi',Xi,'Xj',Xj,'idx',idx,'dofmap',dofmap,'ndof',d,'nb',nb,'M',M, ...
    'kspr',kspr,'sprq',sprq,'Nt',Nt,'Nc',Nc,'kj0',kj0,'kj',kj0,'Fy0',Fy0,'Fy',Fy0,'gap',gap,'kbr',kbr,'Vcap',Vcap,'Bcap',Bcap, ...
    'Tpre',Tpre,'hk',mat.hk,'alpha',P.bolt.alpha,'nbw',P.bolt.nbw,'eps_s',P.bolt.eps_s,'sub',P.bolt.sub, ...
    'dofq',dofq,'dofnode',dofnode,'Ntc',Ntc,'Ncc',Ncc,'Nu',Nu,'An',An,'sec',sec,'SL',SL,'secname',{SN(sec).'}, ...
    'rv',rv,'Lr',Lr,'isang',isang,'tsec',tsec,'b1',b1,'b2',b2,'bw',bw,'tips',tips(:),'xi',P.dyn.xi,'steel_mass',steel,'hwmass',sum(hw(:,2)),'appmass',appm,'total_mass',sum(mn),'base',base,'lam',lam, ...
    'au',au,'av',av,'isbeam',isbeam,'nbeam',nbm,'bm_e',ib,'bm_dof',bdof,'bm_BT',BT,'bm_Iz',Izb,'bm_Iy',Iyb,'bm_Jt',Jtb, ...
    'bm_Mcz',Mcz,'bm_Mcy',Mcy,'Kbc',Kbc,'Kbb',Kbb,'KbRc',KbRc,'KbRb',KbRb,'Kbend',Kbc+Kbb,'KbR',KbRc+KbRb, ...
    'bm_yc',yc,'bm_zc',zc,'apex',apex,'attach',att,'Mwire',Mw,'topnode',topnode,'isline',false,'iscab',false(nb,1), ...
    'cdbar',P.wind.Cd*ones(nb,1),'shbar',ones(nb,1),'layer',layer,'KbRn',KbRn,'baseidx',baseidx,'Mtow',M - Mw, ...
    'cornid',cornid,'axis0',axis0,'baserot',baserot(:),'tipT',tipT(:),'Kfac',Kb,'nbolt',nbu,'freeform',ff);
[m.dgname, ~, m.dgid] = unique(dgl(:), 'stable');  m.dg = dgl(:);  m.dgid = m.dgid(:);
m.dgaddr = cell(numel(m.dgname),1);
for k = 1:numel(m.dgname), m.dgaddr{k} = unique([dga{m.dgid == k}], 'stable'); end
[m.dr_oi, m.dr_oj, m.dr_A1, m.dr_A2] = placement(X, conn, grp, face, layer, cornid, b1, b2, tsec, bw, au, av);
end

function [oi, oj, A1, A2] = placement(X, conn, grp, face, layer, cornid, b1, b2, tsec, bw, au, av)
% Drawing placement of the angles (end offsets from the nodes, and leg directions A1 = connected leg, A2 = outstanding
% leg). Legs: heel on the corner node, flanges along the two faces. Face members (and arm chords): connected leg flat on
% the inside of the leg flange (offset by the leg thickness), bolt gauge line through the leg's gauge line, outstanding
% leg pointing into the tower; the second diagonal of an X lies on the first. Plan bracing: inside the leg corner.
nb = size(conn,1);  oi = zeros(nb,3);  oj = oi;  A1 = au;  A2 = av;
nrm = [0 -1 0; 1 0 0; 0 1 0; -1 0 0];  nn = size(X,1);
cl = zeros(nn,1);  ck = zeros(nn,1);                       % level and corner (A..D) of the tower corner joints
for l = 1:size(cornid,1), for k = 1:4, cl(cornid(l,k)) = l;  ck(cornid(l,k)) = k; end, end
tL = zeros(nn,1);  gL = zeros(nn,1);
for e = find(grp == 1).'
    for s = 1:2
        n = conn(e,s);
        if ck(n) > 0 && (tL(n) == 0 || s == 2)             % size of the leg below the node (above it at the base)
            tt = tsec(e);  bb = max(b1(e), b2(e));
            if isnan(tt) || isnan(bb), bb = bw(e);  tt = 0.1*bb; end
            tL(n) = tt;  gL(n) = 0.55*bb;
        end
    end
end
for e = find(grp ~= 1).'
    Pe = X(conn(e,:),:);  tb = tsec(e);  bb = b1(e);
    if isnan(tb) || isnan(bb), bb = bw(e);  tb = 0.1*bb; end
    sh = zeros(2,3);  nF = [];
    for s = 1:2
        n = conn(e,s);
        if ck(n) == 0, continue; end
        k = ck(n);  l = cl(n);
        kn = cornid(l, mod(k,4)+1);  kp = cornid(l, mod(k-2,4)+1);        % neighbouring corners of the same level
        if grp(e) == 4
            fa = X(kn,:) - X(n,:);  fb = X(kp,:) - X(n,:);  fa(3) = 0;  fb(3) = 0;
            sh(s,:) = gL(n)*(fa/norm(fa) + fb/norm(fb)) - [0 0 layer(e)*tb];
        else
            if (grp(e) == 2 || grp(e) == 3) && face(e) > 0
                F = face(e);
            else
                ed = Pe(2,:) - Pe(1,:);  cand = [k, mod(k-2,4)+1];
                [~,ic] = min(abs(nrm(cand,:)*ed.'));  F = cand(ic);
            end
            if F == k, ko = kn; else, ko = kp; end
            f = X(ko,:) - X(n,:);  f(3) = 0;  f = f/norm(f);
            sh(s,:) = gL(n)*f - (tL(n) + layer(e)*tb)*nrm(F,:);  nF = nrm(F,:);
        end
    end
    Ei = Pe(1,:) + sh(1,:);  Ej = Pe(2,:) + sh(2,:);  e2 = (Ej - Ei)/norm(Ej - Ei);
    if grp(e) == 4
        u = cross([0 0 1], e2);  v = [0 0 -1];
    elseif ~isempty(nF)
        u = cross(nF, e2);  v = -nF;
        if norm(u) < 1e-9, u = A1(e,:); end
        if u(3) > 0, u = -u; end
    else
        continue
    end
    u = u/norm(u);  hs = -0.55*bb*u;                       % heel offset: bolt gauge line on the working line
    oi(e,:) = sh(1,:) + hs;  oj(e,:) = sh(2,:) + hs;  A1(e,:) = u;  A2(e,:) = v;
end
end

function [au, av] = legAxes(X, conn, grp, face)
% unit directions of the two legs of every angle (heel on the bar axis):
% legs: heel at the tower corner, legs along the two faces (pointing inwards);
% face members: one leg in the face plane, the other pointing into the tower; others: one leg pointing down.
nb = size(conn,1);  Xi = X(conn(:,1),:);  Xj = X(conn(:,2),:);
e1 = Xj - Xi;  e1 = e1./max(vecnorm(e1,2,2), eps);
nrm = [0 -1 0; 1 0 0; 0 1 0; -1 0 0];  A1 = zeros(nb,3);  A2 = A1;
for e = 1:nb
    switch grp(e)
        case 1
            sx = sign(Xi(e,1));  sy = sign(Xi(e,2));  if sx == 0, sx = 1; end,  if sy == 0, sy = 1; end
            A1(e,:) = [-sx 0 0];  A2(e,:) = [0 -sy 0];
        case {2,3}
            if face(e) > 0
                nk = nrm(face(e),:);  a2 = cross(nk, e1(e,:));
                if a2(3) < -1e-9 || (abs(a2(3)) <= 1e-9 && sum(a2) < 0), a2 = -a2; end
                A1(e,:) = -nk;  A2(e,:) = a2;
            else
                a2 = cross(e1(e,:), [0 0 1]);  if norm(a2) < 1e-9, a2 = [1 0 0]; end
                A1(e,:) = [0 0 -1];  A2(e,:) = a2;
            end
        otherwise
            a2 = cross(e1(e,:), [0 0 1]);  if norm(a2) < 1e-9, a2 = [1 0 0]; end
            A1(e,:) = [0 0 -1];  A2(e,:) = a2;
    end
end
u = A1 - sum(A1.*e1,2).*e1;  bad = vecnorm(u,2,2) < 1e-6;
if any(bad)
    alt = cross(e1(bad,:), repmat([0 0 1],nnz(bad),1), 2);  z = vecnorm(alt,2,2) < 1e-6;
    alt(z,:) = repmat([1 0 0],nnz(z),1);  u(bad,:) = alt;
end
au = u./max(vecnorm(u,2,2), eps);
av = cross(e1, au, 2);  sg = sign(sum(av.*A2,2));  sg(sg == 0) = 1;  av = av.*sg;
end

function [dgl, dga] = paramGroups(P, rows, ra, ovr, np, armS)
% design group of every member of a generated tower = the table entry its section comes from (ts_setsec writes it):
% LEG-p / DIA-p (panel p), HOR-p (ring at the top of panel p), PLAN-p (plan bracing at the top of panel p), ARMt-TOP /
% BOT / BR (mirrored arms share the groups of the first one), PEAK-LEG / RING / BR, OVR-r (section override row r)
nb = size(rows,1);  dgl = cell(nb,1);  dga = cell(nb,1);
GN = {'LEG','HOR','DIA','PLAN'};  AD = {'legS','horS','diaS','planS'};  RN = {'TOP','BOT','BR'};
CN = {'sec','ring','brace'};  CL = {'PEAK-LEG','PEAK-RING','PEAK-BR'};
nArm = size(P.arms,1);  rep = 1:nArm;
for t = 1:nArm
    for u = 1:t-1
        a = P.arms(u,2:end);  b = P.arms(t,2:end);
        if rep(u) == u && P.arms(u,1) == -P.arms(t,1) && all(a == b | (isnan(a) & isnan(b))) && sameSec(armS(u,:), armS(t,:))
            rep(t) = u;  break
        end
    end
end
for e = 1:nb
    g = rows(e,3);  p = rows(e,5);
    if ovr(e) > 0
        dgl{e} = sprintf('OVR-%d', ovr(e));  dga{e} = {sprintf('over:%d', ovr(e))};
    elseif g <= 4 && p >= 1 && p <= np
        dgl{e} = sprintf('%s-%d', GN{g}, p);  dga{e} = {sprintf('%s:%d', AD{g}, p + (g == 4))};
    elseif g <= 3 && p > np
        dgl{e} = CL{g};  dga{e} = {['cap:' CN{g}]};
    else
        k = find(ra(:,1) == e, 1);
        if isempty(k), dgl{e} = sprintf('MEMBER-%d', e);  dga{e} = {};  continue; end
        t = ra(k,2);  r = ra(k,3);
        dgl{e} = sprintf('ARM%d-%s', rep(t), RN{r});
        dga{e} = arrayfun(@(u) sprintf('armsec:%d:%d', u, r), find(rep == rep(t)), 'UniformOutput', false);
    end
end
end

function s = sameSec(a, b)
s = true;
for i = 1:numel(a)
    x = a{i};  y = b{i};
    if iscell(x), x = x{1}; end
    if iscell(y), y = y{1}; end
    s = s && strcmp(ts_section(x).name, ts_section(y).name);
end
end

function [cornid, LV] = findLevels(X, legn, axis0, levels)
% tower levels of a free-form model: heights with exactly one leg joint in each quadrant A(-,-) B(+,-) C(+,+) D(-,+)
% about the tower axis (levels = the heights to try; empty = every height of a leg joint)
cornid = zeros(0,4);  LV = zeros(1,0);
if isempty(legn), return; end
z = X(legn,3);
if isempty(levels), zs = unique(round(z*1e6)/1e6).'; else, zs = sort(levels(:)).'; end
for zl = zs
    c = legn(abs(z - zl) < 1e-6);
    if numel(c) ~= 4, continue; end
    q = quadrant(X(c,1:2) - axis0(1:2));
    if ~isequal(sort(q(:)).', 1:4), continue; end
    row = zeros(1,4);  row(q) = c;
    if ~isempty(LV) && X(row(1),3) <= LV(end) + 1e-6, continue; end
    cornid(end+1,:) = row;  LV(end+1) = X(row(1),3); %#ok<AGROW>
end
end

function q = quadrant(d)
% A(-,-) = 1, B(+,-) = 2, C(+,+) = 3, D(-,+) = 4; 0 on an axis
q = zeros(size(d,1),1);  t = 1e-9;
q(d(:,1) < -t & d(:,2) < -t) = 1;  q(d(:,1) > t & d(:,2) < -t) = 2;
q(d(:,1) > t & d(:,2) > t) = 3;    q(d(:,1) < -t & d(:,2) > t) = 4;
end

function [face, pan, layer] = freeAttr(X, rows, LV, axis0)
% free-form members: panel (height band between the levels; arms 0), body face (groups 2, 3: the face whose outward
% normal points at the member's mid-point from the tower axis) and layer (second member of a crossing X pair = 1)
nb = size(rows,1);  face = zeros(nb,1);  pan = zeros(nb,1);  layer = zeros(nb,1);
nrm = [0 -1; 1 0; 0 1; -1 0];
Xi = X(rows(:,1),:);  Xj = X(rows(:,2),:);  zm = 0.5*(Xi(:,3) + Xj(:,3));
for e = 1:nb
    g = rows(e,3);
    if g ~= 5, pan(e) = sum(LV < zm(e) - 1e-6); end
    if g == 2 || g == 3
        d = 0.5*(Xi(e,1:2) + Xj(e,1:2)) - axis0(1:2);  [v, f] = max(nrm*d.');
        if norm(d) > 1e-3 && v > 0.5*norm(d), face(e) = f; end
    end
end
cand = find(rows(:,3) == 3 | rows(:,3) == 4);
for a = 1:numel(cand)
    i = cand(a);
    for b = a+1:numel(cand)
        j = cand(b);
        if rows(j,3) ~= rows(i,3) || pan(j) ~= pan(i) || face(j) ~= face(i) || layer(j) > 0, continue; end
        if any(ismember(rows(i,1:2), rows(j,1:2))), continue; end
        r = Xj(i,:) - Xi(i,:);  s = Xj(j,:) - Xi(j,:);  Am = [r(:) -s(:)];
        if rcond(Am.'*Am) < 1e-10, continue; end
        x = Am \ (Xi(j,:) - Xi(i,:)).';
        if all(x > 0.05 & x < 0.95) && norm(Xi(i,:) + x(1)*r - Xi(j,:) - x(2)*s) < 1e-6*max(norm(r), norm(s))
            if layer(i) == 0, layer(j) = 1; end
        end
    end
end
end

function mat = fillmat(mat)
d = struct('fu',490e6,'ecc',[0 2 2 2 2],'restr',[0 2 2 2 2],'rule','ASCE10','beam',[1 0 0 0 0]);
f = fieldnames(d);
for i = 1:numel(f), if ~isfield(mat,f{i}), mat.(f{i}) = d.(f{i}); end, end
end

function b = barlist(spec)
% bar numbers from text such as '12 15-20, 31' (numbers or ranges); numeric input is used as is
if isnumeric(spec), b = spec(:);  b = b(b > 0);  return; end
b = zeros(0,1);  tok = regexp(char(spec), '(\d+)\s*-\s*(\d+)|(\d+)', 'match');
for i = 1:numel(tok)
    v = sscanf(strrep(tok{i},' ',''), '%d-%d');
    if numel(v) == 2, b = [b; (v(1):v(2)).']; else, b = [b; v(1)]; end %#ok<AGROW>
end
end
