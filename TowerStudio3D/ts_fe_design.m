function [C, fe, H] = ts_fe_design(m, pg, pv, opt)
%TS_FE_DESIGN  Member and bolt checks of the tower from a second-order FE analysis at the design loads
%   (EN 1993-1-1 5.2.2(3)a route: global analysis with second-order effects and member imperfections, then
%   cross-section checks; indicative, see ts_fe_checks).
%   The FE model (ts_fe_tower with opt.fe; default: the equivalent bow imperfection of EN 1993-1-1 Table 5.1 for
%   angles, buckling curve b, elastic analysis: L/250, pointing the way each member bends) is loaded with the
%   permanent loads pg, then the variable loads pv up to factor opt.lam (1: the loads as given, e.g. a factored
%   load case or combination; nonlinear, load control). The state at opt.lam is checked by ts_fe_checks.
%   Returns C (ts_fe_checks, plus C.lam reached, C.ok), fe, H (ts_fe_static history of the variable loads).
if nargin < 4, opt = struct(); end
o = struct('fe', struct('imp', 250), 'lam', 1, 'gM0', 1.0);
f = fieldnames(opt);  for i = 1:numel(f), o.(f{i}) = opt.(f{i}); end
if isfield(m,'isline') && m.isline, m = m.tower; end
op = o.fe;  if ~isfield(op,'pimp'), op.pimp = pg + pv; end
fe = ts_fe_tower(m, op);
pgf = ts_fe_map(fe, m, pg);  pvf = ts_fe_map(fe, m, pv);
S0 = ts_fe_state(fe);
if norm(pgf) > 0
    G = ts_fe_static(fe, zeros(fe.ndof,1), pgf, struct('method','load','lam_max',1,'dlam0',0.5,'store',false));
    if ~G.ok || abs(G.lam(end) - 1) > 1e-9, error('ts_fe_design:perm','The tower fails under the permanent loads (%s).', G.msg); end
    S0 = G.S;
end
H = ts_fe_static(fe, pgf, pvf, struct('method','load','lam_max',o.lam,'dlam0',o.lam/4,'S0',S0,'store',true));
C = ts_fe_checks(fe, H.S, struct('gM0', o.gM0));
C.lam = H.lam(end);  C.ok = H.ok && abs(H.lam(end) - o.lam) < 1e-9;  C.msg = H.msg;  C.imp = op;
end
