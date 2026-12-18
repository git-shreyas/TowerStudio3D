function L = ts_loads(m, dirdeg)
%TS_LOADS  Static load patterns (ndof x 1) of the project, SI units.
%   L.pg    self-weight (incl. hardware; wire weight lumped at the attachments, or the explicit wires of a line model)
%   L.pw    wind: power-law profile, drag on every bar from the wind component normal to its axis (lattice members:
%           Cd and shielding factor; wires and insulators of a line model: their own drag coefficient), plus, for a
%           single tower, the drag of the wires on their wind span at the attachments           [N]  (direction P.wind.dir)
%   L.pwt   the same, tower members only (no wires)
%   L.pb    broken-wire longitudinal force (+y) at the arm tip P.wind.break_tip (single tower only)  [N]
%   L.rh    unit horizontal ground-motion influence vector for azimuth dirdeg;  L.rv vertical.
%   Simplified quasi-static wind model: NOT a code-compliant (IEC 60826 / EN 50341 / ASCE 74) load derivation.
P = m.P;  W = P.wind;  n = m.ndof;  g = 9.81;
if nargin < 2, dirdeg = P.dyn.dir; end
pg = zeros(n,1);  z3 = (m.dofq == 3);  pg(z3) = -g*m.M(z3);
phi = W.dir*pi/180;  wv = [cos(phi) sin(phi) 0];
e = (m.Xj-m.Xi)./m.L0;  e = e./vecnorm(e,2,2);  wp = wv - (e*wv.').*e;  awp = sqrt(sum(wp.^2,2));
zm = 0.5*(m.Xi(:,3)+m.Xj(:,3));  V = W.Vref*(max(zm,2)/10).^W.expo;
if isfield(m,'bw'), bw = m.bw; else, bw = sqrt(5*m.area); end   % projected width (angle leg, or sqrt(5A); wire diameter)
if isfield(m,'cdbar'), cdb = m.cdbar; else, cdb = W.Cd*ones(m.nb,1); end
lat = true(m.nb,1);  if isfield(m,'iscab'), lat = ~m.iscab; end
sh = ones(m.nb,1);  sh(lat) = W.shield;  cdb(lat) = W.Cd;
Lp = sqrt(sum((m.Xj-m.Xi).^2,2));                         % current (initial) length: wires use their stressed length
Fb = 0.5*W.rho_air*cdb.*sh.*(bw.*Lp).*V.^2.*awp;
Fv = Fb.*wp;                                               % nb x 3 drag vector on each bar
pw = zeros(n,1);  pwt = zeros(n,1);
for s = 1:2
    nd = m.conn(:,s);
    for q = 1:3
        dq = m.dofmap(nd,q);  ok = dq > 0;
        if any(ok), pw = pw + accumarray(dq(ok), 0.5*Fv(ok,q), [n 1]); end
        ok = ok & lat;
        if any(ok), pwt = pwt + accumarray(dq(ok), 0.5*Fv(ok,q), [n 1]); end
    end
end
pb = zeros(n,1);
isline = isfield(m,'isline') && m.isline;
if ~isline
    if isfield(m,'attach')
        for a = 1:numel(m.attach)
            at = m.attach(a);  dx = m.dofmap(at.node,1);
            if dx > 0 && at.d > 0
                Vt = W.Vref*(max(m.X(at.node,3),2)/10)^W.expo;
                pw(dx) = pw(dx) + 0.5*W.rho_air*W.Cdc*Vt^2*at.d*at.Lw*cos(phi)*abs(cos(phi));
            end
        end
    end
    if isfield(m,'tipT'), Tt = m.tipT; elseif ~isempty(P.arms), Tt = P.arms(:,12); else, Tt = []; end
    if ~isempty(Tt) && ~isempty(m.tips)
        bt = min(max(round(W.break_tip),1),numel(Tt));
        dy = m.dofmap(m.tips(bt),2);  if dy > 0, pb(dy) = Tt(bt); end
    end
end
th = dirdeg*pi/180;  rh = zeros(n,1);  rh(m.dofq==1) = cos(th);  rh(m.dofq==2) = sin(th);
L = struct('pg',pg,'pw',pw,'pwt',pwt,'pb',pb,'rh',rh,'rv',double(z3));
end
