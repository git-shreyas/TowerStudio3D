function G = ts_fe_line_gravity(fe, p, opt)
%TS_FE_LINE_GRAVITY  Static state of an FE line section (ts_fe_line) under gravity (or under the load vector p, on
%   the FE DOFs). The initial geometry is not in equilibrium by itself: the wires are prestressed (catenary at the
%   stringing tension) and pull the towers. As ts_line_gravity does for the bar model, the analysis starts at u = 0
%   with a holding force equal to the internal forces f0 = f(0) and replaces it by the actual loads:
%       f(u) = f0 + lam (p - f0),   lam = 0 -> 1   (load control)
%   Default p: gravity of the bar line model mapped to the FE DOFs. Returns the ts_fe_static history: G.S is the
%   gravity state (check G.ok and G.lam(end) = 1); G.p the load vector, G.f0 the holding force.
if nargin < 2 || isempty(p), L = ts_loads(fe.m);  p = ts_fe_map(fe, fe.m, L.pg); end
if nargin < 3, opt = struct(); end
S0 = ts_fe_state(fe);
f0 = ts_fe_asm(fe, S0);
o = struct('method','load','lam_max',1,'dlam0',0.25,'store',false);
fl = fieldnames(opt);  for i = 1:numel(fl), o.(fl{i}) = opt.(fl{i}); end
G = ts_fe_static(fe, f0, p - f0, o);
G.p = p;  G.f0 = f0;
end
