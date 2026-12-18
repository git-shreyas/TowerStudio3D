function A = ts_design_forces(P, opt)
%TS_DESIGN_FORCES  Member forces of the single tower for the design checks: every used load combination of P.loads.
%   opt.analysis
%     'linear'    (default) first-order linear elastic analysis with rigid joints (no bolt slip) and no member
%                 capacity limits: each primary load case is solved once (K0 \ p) and the combinations follow by
%                 superposition. This is the analysis IS 802, ASCE 10 and EN 50341 design checks assume.
%     'nonlinear' second-order (large-displacement) elastic analysis with bolt slip, no member capacity limits
%                 (an overstressed member keeps its force, so its utilisation can exceed 1), one per combination.
%   A.m (model), A.names / A.notes (combinations), A.N (nb x nk axial force, + tension, N), A.My / A.Mz (beam-column
%   end moments, N m, NaN for pin-ended bars), A.U (ndof x nk), A.R (3 x nk total support reaction on the tower, N),
%   A.Rn (3 x nsup x nk reaction per support), A.dtop (2 x nk top-joint displacement x y, m), A.lam (load reached:
%   1 = full), A.ok, A.msg, A.analysis. The line section (P.line.on) is not used: the wires act through the load cases.
if nargin < 2, opt = struct(); end
an = lower(ts_getf(opt, 'analysis', 'linear'));
prog = ts_getf(opt, 'progress', []);
if isfield(P,'line'), P.line.on = 0; end
m = ts_build(P);  L = P.loads;  cases = L.cases;  comb = L.comb;  nc = numel(cases);
use = find(arrayfun(@(c) logical(c.use), comb));
if isempty(use), error('ts_design_forces:none','No load combination is selected.'); end
nk = numel(use);  F = zeros(nk, nc);  names = {comb(use).name};  notes = cell(1,nk);
for k = 1:nk
    f = comb(use(k)).f;  f = f(:).';  f(isnan(f)) = 0;  n = min(nc, numel(f));  F(k,1:n) = f(1:n);
    notes{k} = ts_getf(comb(use(k)), 'note', '');
end
pv = zeros(m.ndof, nc);  cnote = cell(1,nc);
for i = 1:nc
    [pv(:,i), li] = ts_loadcase(m, cases(i));
    if li.skip || ~isempty(li.msg), cnote{i} = sprintf('%s: %s', cases(i).name, li.msg); end
end
for k = 1:nk                                              % notes of the cases a combination uses
    extra = cnote(F(k,:) ~= 0 & ~cellfun(@isempty, cnote));
    if ~isempty(extra), notes{k} = strjoin([notes(k) extra], '; '); end
end
Pk = pv*F.';                                               % load vector of every combination
ml = m;  ml.Nt(:) = Inf;  ml.Nc(:) = Inf;                  % no capacity caps
nsup = numel(m.base);  N = zeros(m.nb, nk);  U = zeros(m.ndof, nk);  R = zeros(3, nk);  Rn = zeros(3, nsup, nk);
lam = ones(1, nk);  ok = true(1, nk);  msg = cell(1, nk);
switch an
    case 'linear'
        ml.isj(:) = false;                                 % rigid joints
        [~, K] = ts_assemble(zeros(m.ndof,1), ml, ts_state0(ml));
        ws = warning('off', 'all');  U = K \ Pk;  warning(ws);
        if any(~isfinite(U(:))) || norm(K*U - Pk, 'fro') > 1e-6*max(norm(Pk, 'fro'), eps) || max(abs(U(:))) > 1e3
            [mg, okm] = ts_geom('check', P);  %#ok<ASGLU>
            error('ts_design_forces:singular', 'The structure is unstable (singular stiffness). %s', strjoin(mg(2:end), ' '));
        end
        e0 = (m.Xj - m.Xi)./m.L0;
        for k = 1:nk
            uf = [0; U(:,k)];  ux = uf(m.idx);
            N(:,k) = m.kb0.*sum(e0.*(ux(:,4:6) - ux(:,1:3)), 2);
            [R(:,k), Rn(:,:,k)] = linReact(m, N(:,k), U(:,k), e0);
        end
    case 'nonlinear'
        for k = 1:nk
            if ~isempty(prog), prog((k-1)/nk, sprintf('Combination %d of %d: %s', k, nk, names{k})); end
            G = ts_static(ml, zeros(m.ndof,1), Pk(:,k), struct('mode','load','targets',1,'ds0',0.1,'dsmax',0.25));
            [~,~,~,info] = ts_assemble(G.u, ml, G.st);
            U(:,k) = G.u;  N(:,k) = info.N;  R(:,k) = info.Rb;  Rn(:,:,k) = info.Rn;  lam(k) = G.lam(end);
            ok(k) = ~G.failed;  if G.failed, msg{k} = sprintf('stopped at %.0f %% of the load: %s', 100*lam(k), G.msg); end
        end
    otherwise
        error('ts_design_forces:analysis','Unknown analysis "%s" (linear, nonlinear).', an);
end
[My, Mz] = ts_moments(m, U);
top = m.dofmap(m.topnode, 1:2);  dtop = nan(2, nk);
for q = 1:2, if top(q) > 0, dtop(q,:) = U(top(q),:); end, end
A = struct('m',m,'names',{names},'notes',{notes},'F',F,'cases',{{cases.name}},'pv',pv,'N',N,'My',My,'Mz',Mz, ...
           'U',U,'R',R,'Rn',Rn,'dtop',dtop,'lam',lam,'ok',ok,'msg',{msg},'analysis',an,'use',use);
end

function [Rb, Rn] = linReact(m, N, u, e0)
% support reactions of the linear solution (force of the ground on the tower), as ts_assemble with the initial axes
fc = N.*[-e0, e0];  fx = (m.idx == 1);  Rb = zeros(3,1);
for q = 1:3
    cq = [q q+3];  Rb(q) = sum(sum(fc(:,cq).*fx(:,cq)));
    sq = (m.sprq == q);  if any(sq), Rb(q) = Rb(q) - sum(m.kspr(sq).*u(sq)); end
end
if isfield(m,'KbR') && nnz(m.KbR), Rb = Rb + m.KbR*u(:); end
nbs = numel(m.base);  Rn = zeros(3, nbs);
for s = 1:2
    bi = m.baseidx(m.conn(:,s));
    for q = 1:3
        cq = 3*(s-1)+q;  sel = bi > 0 & m.idx(:,cq) == 1;
        if any(sel), Rn(q,:) = Rn(q,:) + accumarray(bi(sel), fc(sel,cq), [nbs 1]).'; end
    end
end
sq = m.sprq > 0;
if any(sq), Rn = Rn - accumarray([m.sprq(sq) m.baseidx(m.dofnode(sq))], m.kspr(sq).*u(sq), [3 nbs]); end
if isfield(m,'KbRn') && nnz(m.KbRn), Rn = Rn + reshape(m.KbRn*u(:), 3, nbs); end
end
