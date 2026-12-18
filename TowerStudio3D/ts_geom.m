function varargout = ts_geom(op, varargin)
%TS_GEOM  Free-form (STAAD-style) tower model: joints, members, supports and attachments, and the editing operations
%   the app's member editor uses. P.geom (on = true) makes ts_build use this table instead of generating the tower.
%     G.nodes   nn x 3   joint coordinates [x y z] (m); joint number = row
%     G.mem     nb x 3   members [joint_i joint_j group], group 1 leg, 2 horizontal, 3 diagonal, 4 plan, 5 arm
%     G.sec     nb x 1   sections ('L100x10', 'L120x80x8' or an area in cm^2 as text)
%     G.dg      nb x 1   design group ('' = automatic: group and panel); members of a group get one section in the design
%     G.K       nb x 1   unbraced length / member length (NaN = P.mat.K of the group)
%     G.nbolt   nb x 1   bolts per member end (NaN = P.bolt.table of the group; 0 = not bolted, continuous)
%     G.sup     ns x 2   supports [joint type], type 1 fixed, 2 pinned (rotations free); springs P.found.kh / kv
%     G.att     na x 8   attachments [joint wire d_mm w_N/m wind_span weight_span T_max_N hardware_kg],
%                        wire 0 none (hardware mass only), 1 phase conductor, 2 earthwire
%     G.levels  tower levels (heights, m) for the corner joints; [] = every height with one leg joint per quadrant
%   Operations (G in, G out unless noted):
%     G = ts_geom('fill', G)                      complete the fields (defaults)
%     G = ts_geom('fromparam', P)                 member table of the generated tower of P (same analysis model)
%     G = ts_geom('blank')                        empty model
%     [G, n] = ts_geom('addjoint', G, xyz)        append joints (rows of xyz); n = their numbers
%     [G, e] = ts_geom('addmember', G, i, j, grp, sec, dg)   join joints i and j (vectors allowed); e = member numbers
%     G = ts_geom('delmember', G, list)           delete members
%     G = ts_geom('deljoint', G, list)            delete joints, their members, supports and attachments; renumber
%     [G, n] = ts_geom('split', G, e, k)          split member e into k equal parts (new joints n)
%     G = ts_geom('mirror', G, plane, list)       copy members list mirrored about x = 0 ('x') or y = 0 ('y')
%     G = ts_geom('merge', G, tol)                merge joints closer than tol (m); drops duplicate / zero members
%     G = ts_geom('compact', G)                   remove joints used by no member, support or attachment
%     G = ts_geom('classify', G, names)           guess member groups from the geometry (names: optional group
%                                                 names per member, e.g. from a STAAD file, used first)
%     [msg, ok] = ts_geom('check', P)             model check: unused joints, duplicates, crossing members without a
%                                                 joint, supports, mechanisms (zero-stiffness modes of the linear model)
switch lower(op)
    case 'fill',      varargout{1} = fill(varargin{1});
    case 'blank',     varargout{1} = fill(struct('on',true));
    case 'fromparam', varargout{1} = fromparam(varargin{1});
    case 'addjoint'
        G = fill(varargin{1});  xyz = varargin{2};  n0 = size(G.nodes,1);
        G.nodes = [G.nodes; xyz];  varargout = {G, (n0+1:n0+size(xyz,1)).'};
    case 'addmember'
        [G, e] = addmember(varargin{:});  varargout = {G, e};
    case 'delmember', varargout{1} = delmember(fill(varargin{1}), varargin{2});
    case 'deljoint',  varargout{1} = deljoint(fill(varargin{1}), varargin{2});
    case 'split'
        [G, n] = splitm(fill(varargin{1}), varargin{2}, varargin{3});  varargout = {G, n};
    case 'mirror',    varargout{1} = mirror(fill(varargin{1}), varargin{2}, varargin{3});
    case 'merge',     varargout{1} = mergej(fill(varargin{1}), varargin{2});
    case 'compact',   varargout{1} = compact(fill(varargin{1}));
    case 'classify'
        nm = {};  if nargin > 2, nm = varargin{2}; end
        varargout{1} = classify(fill(varargin{1}), nm);
    case 'check'
        [msg, ok] = check(varargin{1});  varargout = {msg, ok};
    otherwise
        error('ts_geom:op','Unknown operation "%s".', op);
end
end

% ------------------------------------------------------------------------------------------------------------------
function G = fill(G)
if isempty(G), G = struct(); end
d = struct('on',true,'nodes',zeros(0,3),'mem',zeros(0,3),'sec',{cell(0,1)},'dg',{cell(0,1)},'K',zeros(0,1), ...
           'nbolt',zeros(0,1),'sup',zeros(0,2),'att',zeros(0,8),'levels',[],'name','Free-form tower');
f = fieldnames(d);
for i = 1:numel(f), if ~isfield(G,f{i}) || (isempty(G.(f{i})) && ~strcmp(f{i},'levels')), G.(f{i}) = d.(f{i}); end, end
G.on = logical(G.on);
if size(G.nodes,2) ~= 3, error('ts_geom:nodes','Joint table needs three columns x y z.'); end
nb = size(G.mem,1);
if size(G.mem,2) < 3, G.mem(:,3) = 3; end
G.mem = double(G.mem(:,1:3));
G.sec = cellcol(G.sec, nb, 'L50x5');
G.dg = cellcol(G.dg, nb, '');
G.K = numcol(G.K, nb);  G.nbolt = numcol(G.nbolt, nb);
if size(G.sup,2) < 2, G.sup(:,2) = 1; end
G.sup = double(G.sup(:,1:2));
if size(G.att,2) < 8, G.att(:,end+1:8) = 0; end
G.att = double(G.att(:,1:8));  G.att(isnan(G.att)) = 0;
G.levels = double(G.levels(:)).';
end

function c = cellcol(c, n, dflt)
if ~iscell(c), c = num2cell(c); end
c = c(:);
for i = 1:numel(c)
    if isstring(c{i}), c{i} = char(c{i}); end
    if isnumeric(c{i}), if isempty(c{i}) || isnan(c{i}), c{i} = ''; else, c{i} = sprintf('%g', c{i}); end, end
    c{i} = strtrim(c{i});
end
if numel(c) < n, c(end+1:n) = {dflt}; end
c = c(1:n);
end

function v = numcol(v, n)
v = double(v(:));  if numel(v) < n, v(end+1:n) = NaN; end
v = v(1:n);
end

% ------------------------------------------------------------------------------------------------------------------
function G = fromparam(P)
if isfield(P,'geom'), P.geom = struct('on',false); end
m = ts_build(P);  nb = m.nb;
sec = m.secname(:);
for e = 1:nb                                               % plain areas: back to the number (cm^2)
    s = sec{e};  if numel(s) > 4 && strcmp(s(end-3:end), ' cm2'), sec{e} = s(1:end-4); end
end
A = P.arms;  nArm = size(A,1);
if size(A,2) >= 13, wire = A(:,13); else, wire = double(A(:,8) > 0 & A(:,9) > 0); end
att = zeros(0,8);
for t = 1:nArm, att(end+1,:) = [m.tips(t) wire(t) A(t,8) A(t,9) A(t,10) A(t,11) A(t,12) A(t,7)]; end %#ok<AGROW>
if ~isempty(m.apex)
    c = P.cap;  att(end+1,:) = [m.apex c.wire c.d c.w c.Lw c.Lv ts_getf(c,'T',0) c.mass];
end
G = fill(struct('on',true,'nodes',m.X,'mem',[m.conn m.grp],'sec',{sec},'dg',{m.dg},'K',nan(nb,1), ...
    'nbolt',nan(nb,1),'sup',[m.base(:) 1 + double(~m.baserot(:))],'att',att,'levels',P.lev.z(:).','name',P.name));
end

% ------------------------------------------------------------------------------------------------------------------
function [G, e] = addmember(G, i, j, grp, sec, dg)
G = fill(G);  i = i(:);  j = j(:);  n = numel(i);  nn = size(G.nodes,1);
if nargin < 4 || isempty(grp), grp = 3; end
if nargin < 5 || isempty(sec), sec = 'L50x5'; end
if nargin < 6, dg = ''; end
if numel(j) ~= n, error('ts_geom:join','Give as many end joints as start joints.'); end
if any(i < 1 | i > nn | j < 1 | j > nn | i == j), error('ts_geom:join','Joints must exist (1 to %d) and differ.', nn); end
grp = grp(:).*ones(n,1);
if ~iscell(sec), sec = repmat({sec}, n, 1); end
if ~iscell(dg), dg = repmat({dg}, n, 1); end
nb0 = size(G.mem,1);
G.mem = [G.mem; i j grp];  G.sec = [G.sec; sec(:)];  G.dg = [G.dg; dg(:)];
G.K = [G.K; nan(n,1)];  G.nbolt = [G.nbolt; nan(n,1)];
e = (nb0+1:nb0+n).';
end

function G = delmember(G, list)
k = true(size(G.mem,1),1);  list = list(list >= 1 & list <= numel(k));  k(list) = false;
G.mem = G.mem(k,:);  G.sec = G.sec(k);  G.dg = G.dg(k);  G.K = G.K(k);  G.nbolt = G.nbolt(k);
end

function G = deljoint(G, list)
nn = size(G.nodes,1);  list = unique(list(list >= 1 & list <= nn));
if isempty(list), return; end
G = delmember(G, find(any(ismember(G.mem(:,1:2), list), 2)));
G.sup = G.sup(~ismember(G.sup(:,1), list),:);  G.att = G.att(~ismember(G.att(:,1), list),:);
keep = true(nn,1);  keep(list) = false;  map = zeros(nn,1);  map(keep) = 1:nnz(keep);
G.nodes = G.nodes(keep,:);  G.mem(:,1:2) = map(G.mem(:,1:2));  G.sup(:,1) = map(G.sup(:,1));  G.att(:,1) = map(G.att(:,1));
end

function [G, nw] = splitm(G, e, k)
k = max(2, round(k));  i = G.mem(e,1);  j = G.mem(e,2);
pts = G.nodes(i,:) + ((1:k-1).'/k).*(G.nodes(j,:) - G.nodes(i,:));
[G, nw] = ts_geom('addjoint', G, pts);
ch = [i; nw; j];  r = G.mem(e,3);  s = G.sec{e};  d = G.dg{e};  K = G.K(e);  nbo = G.nbolt(e);
G.mem(e,1:2) = [ch(1) ch(2)];                              % the first piece keeps the member number
for q = 2:k
    [G, en] = addmember(G, ch(q), ch(q+1), r, s, d);  G.K(en) = K;  G.nbolt(en) = nbo;
end
end

function G = mirror(G, plane, list)
if isempty(list), list = 1:size(G.mem,1); end
ax = 1 + strcmpi(plane,'y');  nn = size(G.nodes,1);
used = unique(reshape(G.mem(list,1:2), [], 1));
Xm = G.nodes(used,:);  Xm(:,ax) = -Xm(:,ax);
map = zeros(nn,1);
for q = 1:numel(used)                                      % reuse a joint already at the mirrored position
    d = sqrt(sum((G.nodes - Xm(q,:)).^2, 2));  [dm, k] = min(d);
    if dm < 1e-6, map(used(q)) = k; else, [G, nw] = ts_geom('addjoint', G, Xm(q,:));  map(used(q)) = nw; end
end
for e = list(:).'
    a = map(G.mem(e,1));  b = map(G.mem(e,2));
    if a == b || any(all(sort(G.mem(:,1:2),2) == sort([a b]),2)), continue; end
    [G, en] = addmember(G, a, b, G.mem(e,3), G.sec{e}, G.dg{e});  G.K(en) = G.K(e);  G.nbolt(en) = G.nbolt(e);
end
end

function G = mergej(G, tol)
nn = size(G.nodes,1);  map = (1:nn).';
for a = 1:nn
    if map(a) ~= a, continue; end
    d = sqrt(sum((G.nodes(a+1:end,:) - G.nodes(a,:)).^2, 2));
    k = a + find(d < tol);  map(k(map(k) == k)) = a;
end
G.mem(:,1:2) = map(G.mem(:,1:2));  G.sup(:,1) = map(G.sup(:,1));  G.att(:,1) = map(G.att(:,1));
[~, ia] = unique(G.sup(:,1), 'stable');  G.sup = G.sup(ia,:);
bad = G.mem(:,1) == G.mem(:,2);                            % zero-length and duplicate members
[~, ia] = unique(sort(G.mem(:,1:2),2), 'rows', 'stable');  dup = true(size(bad));  dup(ia) = false;
G = delmember(G, find(bad | dup));
G = compact(G);
end

function G = compact(G)
nn = size(G.nodes,1);  used = false(nn,1);
used(G.mem(:,1:2)) = true;  used(G.sup(:,1)) = true;  used(G.att(:,1)) = true;
G = deljoint(G, find(~used));
end

% ------------------------------------------------------------------------------------------------------------------
function G = classify(G, names)
% groups from names first (LEG, HORIZ, DIAG/BRAC, PLAN/HIP, ARM/CROSS), else from the geometry: arms reach outside
% the body; legs run along the corners; members in a horizontal plane on a face are horizontals, inside it plan
% bracing; the rest are diagonals
X = G.nodes;  nb = size(G.mem,1);  grp = zeros(nb,1);
if nargin > 1 && ~isempty(names)
    pat = {'LEG',1; 'HOR',2; 'DIAG',3; 'BRAC',3; 'PLAN',4; 'HIP',4; 'ARM',5; 'CROSS',5; 'PEAK',1};
    for e = 1:min(nb, numel(names))
        s = upper(names{e});
        for r = 1:size(pat,1), if ~isempty(strfind(s, pat{r,1})), grp(e) = pat{r,2};  break; end, end %#ok<STREMP>
    end
end
if all(grp > 0), G.mem(:,3) = grp;  return; end
ax = mean(X(:,1:2), 1);  H = max(X(:,3)) - min(X(:,3));  bz = max(0.05*H, 1e-6);
dx = abs(X(:,1) - ax(1));  dy = abs(X(:,2) - ax(2));
% body envelope at every joint height: corner joints have both |dx| and |dy| at the largest values of the joints
% that have both offsets non-zero (arms stick out in one direction only, at small |dy| or |dx|)
both = dx > 1e-6 & dy > 1e-6;  corner = false(size(X,1),1);  outside = false(size(X,1),1);
for n = 1:size(X,1)
    near = both & abs(X(:,3) - X(n,3)) <= bz;
    if ~any(near), outside(n) = true;  continue; end
    mx = max(dx(near));  my = max(dy(near));
    corner(n) = both(n) && dx(n) >= 0.97*mx && dy(n) >= 0.97*my;
    outside(n) = dx(n) > 1.05*mx || dy(n) > 1.05*my;
end
for e = find(grp == 0).'
    i = G.mem(e,1);  j = G.mem(e,2);  v = X(j,:) - X(i,:);  L = norm(v);
    if outside(i) || outside(j), grp(e) = 5;
    elseif corner(i) && corner(j) && abs(v(3)) > 0.85*L, grp(e) = 1;
    elseif abs(v(3)) < 1e-3*L
        mid = 0.5*(X(i,1:2) + X(j,1:2)) - ax;
        if corner(i) && corner(j) && (abs(X(i,1)-X(j,1)) < 1e-6 || abs(X(i,2)-X(j,2)) < 1e-6), grp(e) = 2;
        elseif norm(mid) < 0.5*max(dx(i), dy(i)) || ~(corner(i) || corner(j)), grp(e) = 4;
        else, grp(e) = 2; end
    else
        grp(e) = 3;
    end
end
G.mem(:,3) = grp;
end

% ------------------------------------------------------------------------------------------------------------------
function [msg, ok] = check(P)
msg = {};  ok = true;
if isfield(P,'geom') && isstruct(P.geom) && ts_getf(P.geom,'on',false), G = fill(P.geom);
elseif isfield(P,'lev'), G = fromparam(P);  P.geom = G;               % generated tower: check its member table
else, G = fill(P);  P = struct('geom', G); end
nn = size(G.nodes,1);  nb = size(G.mem,1);
if nb == 0, msg = {'No members.'};  ok = false;  return; end
bad = find(any(G.mem(:,1:2) < 1 | G.mem(:,1:2) > nn, 2));
if ~isempty(bad), msg{end+1} = sprintf('Members joined to joints that do not exist: %s', lst(bad));  ok = false;  return; end
used = false(nn,1);  used(G.mem(:,1:2)) = true;
if any(~used), msg{end+1} = sprintf('Joints not joined to any member: %s', lst(find(~used))); end %#ok<FNDSB>
[~, ia] = unique(sort(G.mem(:,1:2),2), 'rows', 'stable');  dup = setdiff(1:nb, ia);
if ~isempty(dup), msg{end+1} = sprintf('Duplicate members (same two joints): %s', lst(dup));  ok = false; end
L = sqrt(sum((G.nodes(G.mem(:,2),:) - G.nodes(G.mem(:,1),:)).^2, 2));
if any(L < 1e-6), msg{end+1} = sprintf('Zero-length members: %s', lst(find(L < 1e-6)));  ok = false; end %#ok<FNDSB>
if isempty(G.sup), msg{end+1} = 'No supports.';  ok = false; end
for k = 1:numel(G.sec)
    try, ts_section(G.sec{k}); catch err, msg{end+1} = sprintf('Member %d: %s', k, err.message);  ok = false; end %#ok<AGROW>
end
% members that cross without a common joint (X pairs are fine when they are bolted at the crossing in the FE model)
if ok
    try
        Pm = P;  if ~isfield(Pm,'lev'), Pm = ts_default_spec();  Pm.geom = G; end
        Pm.geom.on = true;  m = ts_build(Pm);
        msg{end+1} = sprintf('%d joints, %d members, %d supports, %d attachments, %d tower levels, steel %.2f t.', ...
            m.nn, m.nb, numel(m.base), size(G.att,1), size(m.cornid,1), m.steel_mass/1e3);
        % mechanism check: linear stiffness without bolt slip, smallest eigenvalues
        ml = m;  ml.isj(:) = false;  ml.Nt(:) = Inf;  ml.Nc(:) = Inf;
        [~, K] = ts_assemble(zeros(m.ndof,1), ml, ts_state0(ml));
        K = full((K + K.')/2);  sc = max(abs(diag(K)));
        [V, D] = eig(K);  ev = diag(D)/sc;  z = find(ev < 1e-10);
        if ~isempty(z)
            ok = false;  nd = [];
            for q = z(:).'
                [~, k] = max(abs(V(:,q)));  nd(end+1) = m.dofnode(k); %#ok<AGROW>
            end
            msg{end+1} = sprintf(['Unstable: %d zero-stiffness mode(s) (a mechanism: joints that can move without ' ...
                'straining a member). Largest motion at joint(s) %s. Add bracing or make the members there beam-columns.'], ...
                numel(z), lst(unique(nd)));
        else
            msg{end+1} = sprintf('Stable: smallest stiffness eigenvalue %.3g of the largest diagonal term.', min(ev));
        end
    catch err
        msg{end+1} = ['Model does not build: ' err.message];  ok = false;
    end
end
end

function s = lst(v)
v = v(:).';  if numel(v) > 12, s = [sprintf('%d ', v(1:12)) sprintf('... (%d in all)', numel(v))]; else, s = strtrim(sprintf('%d ', v)); end
end
