function R = ts_combos(P, opt)
%TS_COMBOS  Load combinations (P.loads) on the single tower (P.line.on = 0) or on the line section (P.line.on = 1,
%   built with bare wires: ice comes from the load cases).
%   Primary cases P.loads.cases(i) (name, type, p: see ts_loadcase); combinations P.loads.comb(k) (name, use,
%   f = factor per case, note). Each used combination is a nonlinear static analysis under
%       p_k = sum_i f(k,i) p_i
%   applied proportionally (load factor 0 -> 1) from the unloaded tower, or for the line section from the prestressed
%   initial geometry (ts_line_gravity). In the line section a broken-wire case with a nonzero factor cuts that span
%   (its bars go slack and carry no load), so the residual load comes out of the analysis.
%   opt.progress(fraction, text)  optional progress callback.
%   R.m model;  R.names, R.notes;  R.U, R.N, R.DJ (state at the end of each combination);  R.lam (load factor
%   reached: 1 = full load);  R.failed;  R.util (nb x ncomb governing utilisation, ts_checks);  R.env (member checks
%   of the governing combination of every bar, column Combination);  R.summary (table per combination);
%   R.legs (single tower: vertical reaction of each leg per combination, + compression / - uplift);  R.T (checks).
if nargin < 2, opt = struct(); end
prog = ts_getf(opt, 'progress', []);
L = P.loads;  cases = L.cases;  comb = L.comb;  nc = numel(cases);
use = find(arrayfun(@(c) logical(c.use), comb));
if isempty(use), error('ts_combos:none','No combination is selected.'); end
if P.line.on, P.line.ice = [0 0];  m = ts_line(P); else, m = ts_build(P); end
isline = m.isline;
pv = zeros(m.ndof, nc);  cut = cell(1,nc);  note = cell(1,nc);
for i = 1:nc
    [pv(:,i), li] = ts_loadcase(m, cases(i));
    cut{i} = li.cut;  if li.skip || ~isempty(li.msg), note{i} = sprintf('%s: %s', cases(i).name, li.msg); end
end
nk = numel(use);
U = zeros(m.ndof, nk);  N = zeros(m.nb, nk);  DJ = zeros(m.nb, nk);  util = zeros(m.nb, nk);  lam = zeros(1,nk);
failed = false(1,nk);  T = cell(1,nk);  Rr = zeros(3,nk);  legs = zeros(numel(m.base), nk);  msgs = cell(1,nk);
names = {comb(use).name};  notes = cell(1,nk);
for kk = 1:nk
    c = comb(use(kk));  f = zeros(1,nc);  f(1:min(nc,numel(c.f))) = c.f(1:min(nc,numel(c.f)));  f(isnan(f)) = 0;
    if ~isempty(prog), prog((kk-1)/nk, sprintf('Combination %d of %d: %s', kk, nk, c.name)); end
    p = pv*f(:);  mk = m;  extra = note(f ~= 0 & ~cellfun(@isempty, note));
    if isline
        ck = vertcat(cut{f ~= 0});
        if ~isempty(ck)
            bc = [];  nd = [];
            for r = 1:size(ck,1)
                bc = [bc m.wires(ck(r,1)).sbars{ck(r,2)}]; %#ok<AGROW>
                nd = [nd m.wires(ck(r,1)).snodes{ck(r,2)}]; %#ok<AGROW>
            end
            mk.L0(bc) = 1.5*m.L0(bc);  mk.kb(bc) = 1e-3*m.kb(bc);   % cut span: slack, (practically) no force
            dq = m.dofmap(nd,1:3);  p(dq(dq > 0)) = 0;     % and no load on its nodes
            extra{end+1} = sprintf('%d span(s) cut', size(ck,1)); %#ok<AGROW>
        end
        G = ts_line_gravity(mk, p);
    else
        G = ts_static(mk, zeros(m.ndof,1), p, struct('mode','load','targets',1,'ds0',0.1,'dsmax',0.25));
    end
    [~,~,~,info] = ts_assemble(G.u, mk, G.st);
    U(:,kk) = G.u;  N(:,kk) = info.N;  DJ(:,kk) = G.DJ(:,end);  lam(kk) = G.lam(end);  failed(kk) = G.failed;
    B = ts_beam_env(mk, G.u, info.N);
    T{kk} = ts_checks(mk, info.N, info.N, DJ(:,kk), B);  util(:,kk) = T{kk}.Util_governing;
    if isline, Rr(:,kk) = info.Rg(:,m.mtower); else, Rr(:,kk) = info.Rb;  legs(:,kk) = info.Rn(3,:).'; end
    if failed(kk), extra{end+1} = sprintf('stopped at %.0f %% of the load: %s', 100*lam(kk), G.msg); end %#ok<AGROW>
    msgs{kk} = strjoin(extra, '; ');  notes{kk} = ts_getf(c, 'note', '');
end
if ~isempty(prog), prog(1, 'Envelope'); end
% envelope: every bar takes the check row of its governing combination
[~, gk] = max(util, [], 2);
env = T{1};  vn = varnames(env);
for kk = 2:nk
    rows = find(gk == kk);
    if isempty(rows), continue; end
    for v = 1:numel(vn)
        col = env.(vn{v});  ck = T{kk}.(vn{v});  col(rows) = ck(rows);  env.(vn{v}) = col;
    end
end
env.Combination = reshape(names(gk), [], 1);
% summary per combination
top = m.dofmap(m.topnode, 1:2);  rows = cell(nk, 13);
for kk = 1:nk
    [um, ib] = max(util(:,kk));
    dx = NaN;  dy = NaN;  if top(1) > 0, dx = 1e3*U(top(1),kk); end, if top(2) > 0, dy = 1e3*U(top(2),kk); end
    lc = NaN;  lu = NaN;  if ~isline, lc = max(legs(:,kk))/1e3;  lu = max(0, -min(legs(:,kk)))/1e3; end
    rows(kk,:) = {names{kk}, round(lam(kk),3), ~failed(kk), round(um,3), ib, round(dx,1), round(dy,1), ...
                  round(Rr(1,kk)/1e3,2), round(Rr(2,kk)/1e3,2), round(Rr(3,kk)/1e3,2), round(lc,2), round(lu,2), ...
                  strjoin(nonempty([notes(kk) msgs(kk)]), ' | ')};
end
summary = cell2table(rows, 'VariableNames', {'Combination','Load_reached','Converged','Max_util','Governing_bar', ...
    'Top_dx_mm','Top_dy_mm','Rx_kN','Ry_kN','Rz_kN','Leg_max_compression_kN','Leg_max_uplift_kN','Notes'});
R = struct('m',m,'names',{names},'notes',{notes},'U',U,'N',N,'DJ',DJ,'lam',lam,'failed',failed,'util',util, ...
           'env',env,'summary',summary,'legs',legs,'T',{T},'use',use,'reactions',Rr);
end

function c = nonempty(c)
c = c(~cellfun(@isempty, c));
end

function vn = varnames(T)
if isstruct(T), vn = fieldnames(T); else, vn = T.Properties.VariableNames; end
end
