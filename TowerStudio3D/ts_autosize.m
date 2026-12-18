function [P, H] = ts_autosize(P, opt)
%TS_AUTOSIZE  Choose the lightest catalogue angle for every design group so that all its members pass the code
%   check (ts_code_check), re-analyse with the new sections and repeat until no section changes.
%     [P, H] = ts_autosize(P, opt)
%   opt         the options of ts_code_check (code, e1, p1, gM, threads, painted, tmin, lim, redundant) and of
%               ts_design_forces (analysis), plus
%     catalogue   cell of sections to choose from (default: equal angles 45x4 ... 200x25, see below)
%     maxit       largest number of analysis / sizing cycles (default 8)
%     keep        cell of design-group labels whose sections are not changed
%     bolts       true: a group whose bolts fail even with the largest angle is still sized for the rest, and
%                 the bolts it needs are reported (default true; bolts are never changed here)
%     progress    function handle f(fraction, message) (optional)
%   P           the project with the chosen sections written into its tables (or member table)
%   H           history: H.it(k) with fields mass (t, steel with the connection factor), umax, changed (labels), fail (labels), and H.groups (final
%               table: label, section before, section after, utilisation, governing check), H.C (last code check),
%               H.A (last design forces), H.converged, H.msg
%   Sections are chosen per design group, so members that share a table entry stay alike (mirrored arms, the four
%   faces of a panel). A group whose members fail with every catalogue section gets the strongest section and is
%   listed as failing. Bolts per end are not changed: the bolts each group needs are in the code-check tables.
if nargin < 2, opt = struct(); end
cat0 = ts_getf(opt, 'catalogue', {});
if isempty(cat0), cat0 = catalogue(); end
maxit = ts_getf(opt, 'maxit', 8);  keep = ts_getf(opt, 'keep', {});  prog = ts_getf(opt, 'progress', []);
o = ts_code_check('opt', opt);
% catalogue sections, lightest first
CS = cellfun(@(s) ts_section(s), cat0);
[~, io] = sort([CS.A]);  CS = CS(io);  cat0 = cat0(io);
nc = numel(CS);
S1 = struct('A',[CS.A].','rv',[CS.rv].','b1',[CS.b1].','b2',[CS.b2].','t',[CS.t].','wt',[CS.wt].','isangle',[CS.isangle].');
H = struct('it', struct('mass',{},'umax',{},'changed',{},'fail',{}), 'groups', {{}}, 'C', [], 'A', [], 'converged', false, 'msg', '');
seen = {};
m0 = ts_build(P);  before = groupSecs(m0);
for it = 1:maxit
    if ~isempty(prog), prog((it-1)/maxit, sprintf('Cycle %d: analysing', it)); end
    A = ts_design_forces(P, opt);  m = A.m;
    Nmax = max(A.N, [], 2);  Nmin = min(A.N, [], 2);
    D = ts_code_check('data', m, o);
    ng = numel(m.dgname);  pick = cell(ng,1);  fail = false(ng,1);
    for k = 1:ng
        sel = find(m.dgid == k);
        if any(strcmp(keep, m.dgname{k})) || isempty(m.dgaddr{k}) && ~m.freeform
            pick{k} = m.secname{sel(1)};  continue
        end
        Dk = subD(D, sel);  nk = numel(sel);
        best = 0;  bestNoBolt = 0;  score = -Inf(nc,1);
        for c = 1:nc
            Sk = repS(S1, c, nk);
            R = ts_code_check('eval', Dk, Sk, Nmax(sel), Nmin(sel), m.P.mat, o);
            okm = all([R.uc R.ut R.slr] <= 1 + 1e-9, 2) & R.flagok;
            okb = R.ub <= 1 + 1e-9 | isnan(R.ub);
            if all(okm & okb), best = c; break; end
            if bestNoBolt == 0 && all(okm), bestNoBolt = c; end
            score(c) = -max(max([R.uc R.ut R.slr], [], 2)) - 10*any(~R.flagok);
        end
        if best == 0 && ts_getf(opt, 'bolts', true), best = bestNoBolt; end
        if best == 0, [~, best] = max(score);  fail(k) = true; end
        pick{k} = cat0{best};
    end
    % write the picks; a table entry used by several groups takes the largest pick
    addrSec = containers.Map();  addrA = containers.Map();
    changed = {};
    for k = 1:ng
        sel = find(m.dgid == k);  cur = m.secname{sel(1)};
        if ~strcmp(normSec(cur), normSec(pick{k})), changed{end+1} = m.dgname{k}; end %#ok<AGROW>
        ad = m.dgaddr{k};
        if m.freeform, ad = {['geom:' m.dgname{k}]}; end
        Ak = ts_section(pick{k}).A;
        for j = 1:numel(ad)
            if ~isKey(addrA, ad{j}) || Ak > addrA(ad{j}), addrA(ad{j}) = Ak;  addrSec(ad{j}) = pick{k}; end
        end
    end
    ks = keys(addrSec);
    for j = 1:numel(ks)
        if strncmp(ks{j}, 'geom:', 5), P = ts_setsec(P, ks{j}, addrSec(ks{j}), m);
        else, P = ts_setsec(P, ks{j}, addrSec(ks{j})); end
    end
    C = ts_code_check(m, A, o);
    H.it(it) = struct('mass', m.steel_mass/1e3, 'umax', max(C.u), 'changed', {changed}, 'fail', {m.dgname(fail)});
    H.C = C;  H.A = A;
    if ~isempty(prog), prog(it/maxit, sprintf('Cycle %d: %d groups changed', it, numel(changed))); end
    if isempty(changed)
        H.converged = true;  H.msg = sprintf('Converged after %d analysis cycle(s): no section changed in the last one.', it);
        break
    end
    key = strjoin(cellfun(@(k) addrSec(k), ks, 'UniformOutput', false), '|');
    if any(strcmp(seen, key))
        H.msg = sprintf('Stopped after %d cycles: the sections repeat (the choice alternates between two sets); the last set is kept and re-checked.', it);
        break
    end
    seen{end+1} = key; %#ok<AGROW>
end
if ~H.converged
    % final check of what is written into P (the last cycle changed sections)
    A = ts_design_forces(P, opt);  H.A = A;  H.C = ts_code_check(A.m, A, o);
    if isempty(H.msg), H.msg = sprintf('Stopped after %d cycles (the limit) with sections still changing; the last set is checked.', maxit); end
    H.it(end+1) = struct('mass', A.m.steel_mass/1e3, 'umax', max(H.C.u), 'changed', {{}}, 'fail', {A.m.dgname(~H.C.gok)});
end
mF = H.A.m;  after = groupSecs(mF);
G = cell(numel(mF.dgname)+1, 6);  G(1,:) = {'Design group','Section before','Section after','Util','Governs','Status'};
for k = 1:numel(mF.dgname)
    b = '-';  i0 = find(strcmp(before(:,1), mF.dgname{k}), 1);  if ~isempty(i0), b = before{i0,2}; end
    G(k+1,:) = {mF.dgname{k}, b, after{k,2}, H.C.G{k+1,6}, H.C.G{k+1,7}, H.C.G{k+1,11}};
end
H.groups = G;
end

% ------------------------------------------------------------------------------------------------------------------
function c = catalogue()
% equal-leg angles (leg x thickness, mm) as rolled for transmission towers (IS 808 / EN 10056-1 sizes); all section
% properties are computed by ts_section from these dimensions
L = [45 4; 45 5; 50 4; 50 5; 50 6; 55 5; 55 6; 60 5; 60 6; 60 8; 65 5; 65 6; 65 8; 70 5; 70 6; 70 8; 75 5; 75 6; 75 8; ...
     80 6; 80 8; 80 10; 90 6; 90 7; 90 8; 90 10; 90 12; 100 6; 100 7; 100 8; 100 10; 100 12; 110 8; 110 10; 110 12; ...
     120 8; 120 10; 120 12; 130 8; 130 10; 130 12; 150 10; 150 12; 150 15; 150 18; 200 12; 200 15; 200 16; 200 20; 200 25];
c = arrayfun(@(i) sprintf('L%dx%d', L(i,1), L(i,2)), (1:size(L,1)).', 'UniformOutput', false);
end

function G = groupSecs(m)
G = cell(numel(m.dgname), 2);
for k = 1:numel(m.dgname)
    sel = find(m.dgid == k);  G(k,:) = {m.dgname{k}, strjoin(unique(m.secname(sel)).', ', ')};
end
end

function s = normSec(s)
s = upper(strrep(strrep(char(s), ' ', ''), 'CM2', ''));
try, S = ts_section(s);  s = S.name; catch, end
end

function D2 = subD(D, sel)
f = fieldnames(D);  D2 = D;
for i = 1:numel(f), D2.(f{i}) = D.(f{i})(sel); end
end

function S = repS(S1, c, n)
f = fieldnames(S1);  S = S1;
for i = 1:numel(f), S.(f{i}) = repmat(S1.(f{i})(c), n, 1); end
end
