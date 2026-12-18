function C = ts_line_damping(m, K, xi, xi_c)
%TS_LINE_DAMPING  Damping matrix of a line-section model.
%   Towers: Rayleigh damping with ratio xi at the first two frequencies of one tower (m.ftower); the mass-proportional
%   part acts on tower DOFs only. Wires: mass-proportional damping with ratio xi_c at the fundamental frequency of the
%   longest-tensioned wire (taut-string estimate), plus the small stiffness-proportional part of the tower Rayleigh
%   pair. (A single Rayleigh pair for the whole line would over-damp the slow wire modes by an order of magnitude.)
%   K  tangent at the gravity state.
if nargin < 4, xi_c = m.P.line.xi_c; end
w1 = 2*pi*m.ftower(1);  w2 = 2*pi*m.ftower(2);
a0 = 2*xi*w1*w2/(w1+w2);  a1 = 2*xi/(w1+w2);
tw = (1:m.ndof).' <= m.ntow*m.nd1;
fc = Inf;
for r = 1:numel(m.wires)
    W = m.wires(r);  e = W.bars(1);  mu = m.M(m.dofmap(m.conn(e,2),1))/(m.L0(e));   % mass per length near the anchor
    fc = min(fc, sqrt(W.H/max(mu,eps))/(2*m.span));
end
cm = 2*xi_c*2*pi*fc;
cd = a0*m.M.*tw + cm*m.M.*~tw;
C = spdiags(cd, 0, m.ndof, m.ndof) + a1*sparse(K);
end
