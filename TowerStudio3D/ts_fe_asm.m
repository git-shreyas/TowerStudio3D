function [f, K, stn, out] = ts_fe_asm(fe, S, given)
%TS_FE_ASM  Internal force vector f (ndof x 1) and sparse tangent K of a fibre-beam model at state S
%   (S.U, S.R, S.st: see ts_fe_state), including the support springs and the link elements (bolt-slip connectors
%   and trusses, ts_fe_link; their output in out.link). stn is the trial fibre state at S
%   (commit it after convergence); out is the element output of ts_fe_elem.
%   given (optional): local element forces for the initial-stress stiffness only (see ts_fe_elem); then f = 0
%   and K is that stiffness, without springs.
if nargin < 3, given = []; end
n = fe.ndof;
[fg, Kg, stn, out] = ts_fe_elem(fe, S.U, S.R, S.st, given);
if isempty(given)
    f = accumarray(fe.edof(fe.fmask), fg(fe.fmask), [n 1]);
    ut = zeros(n,1);
    for q = 1:3, d = fe.dof(:,q);  ok = d > 0;  ut(d(ok)) = S.U(ok,q); end
    f = f + fe.kdof.*ut;
else
    f = zeros(n,1);
end
if nargout > 1
    K = sparse(fe.kI, fe.kJ, Kg(fe.kmask), n, n);
    if isempty(given), K = K + spdiags(fe.kdof, 0, n, n); end
end
if (isfield(fe,'cn') && ~isempty(fe.cn)) || (isfield(fe,'tr') && ~isempty(fe.tr))   % connectors and trusses
    if isempty(given)
        [fl, Kl, stl, ol] = ts_fe_link(fe, S);
        f = f + fl;  out.link = ol;
        if isfield(stl,'cz'), stn.cz = stl.cz;  stn.cd = stl.cd; end
    else
        g = given;  if ~isfield(g,'cN'), g.cN = zeros(numel(ts_getf(fe.cn,'J',[])),1); end
        if ~isfield(g,'tN'), g.tN = zeros(numel(ts_getf(fe.tr,'n1',[])),1); end
        [~, Kl] = ts_fe_link(fe, S, g);
    end
    if nargout > 1, K = K + Kl; end
end
end
