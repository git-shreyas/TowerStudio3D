function G = ts_line_gravity(m, p)
%TS_LINE_GRAVITY  Static state of a line-section model (ts_line) under gravity (or under the load vector p).
%   The initial geometry is not in equilibrium by itself: the wires are prestressed (catenary at the stringing
%   tension H, and with dead-ended wires or a cut span the wire pulls the towers). The analysis starts from u = 0
%   with a holding force equal to the internal forces f0 = f(0) and replaces it gradually by the actual loads:
%       f(u) = f0 + lam (p - f0),   lam = 0 -> 1
%   so at lam = 1 the state is the true equilibrium under p. Default p = gravity (ts_loads). Returns the ts_static
%   history; G.u, G.st = final state (check G.failed).
if nargin < 2 || isempty(p), Lg = ts_loads(m);  p = Lg.pg; end
f0 = ts_assemble(zeros(m.ndof,1), m, ts_state0(m));
G = ts_static(m, f0, p - f0, struct('mode','load','targets',1,'ds0',0.1,'dsmax',0.25));
end
