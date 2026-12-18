function f = ts_aero(u, v, t, m, A)
%TS_AERO  Quasi-steady aerodynamic forces on the wire bars A.bars of a line model (galloping of iced conductors).
%   Each bar sees the relative air velocity  V_r = U(t) (z/10)^expo e_w - v  (v = mean of its end velocities), taken
%   normal to its current axis. In the plane normal to the bar: a = wind direction (normal part), b = upward normal.
%   Angle of the relative wind psi = atan2(V_b, V_a); angle of attack alpha = alpha0 + psi; drag along the relative
%   wind and lift normal to it (rotated +90 deg towards b):
%       F = 1/2 rho D L |V_n|^2 ( C_D(alpha) d + C_L(alpha) l )
%   With small vertical velocity zdot, psi = -zdot/U and the vertical force has the damping term
%   -1/2 rho U D (C_D + dC_L/dalpha) zdot: negative (galloping) when C_D + dC_L/dalpha < 0 (Den Hartog).
%   No torsional degree of freedom of the conductor (the ice angle is fixed): a 2-DOF (vertical-horizontal) model.
%   A from ts_aero_setup. Returns f (ndof x 1).
uf = [0; u(:)];  vf = [0; v(:)];  I = m.idx(A.bars,:);
ux = reshape(uf(I), size(I));  vx = reshape(vf(I), size(I));
ev = (m.Xj(A.bars,:) + ux(:,4:6)) - (m.Xi(A.bars,:) + ux(:,1:3));
Le = sqrt(sum(ev.^2,2));  e = ev./Le;
if numel(A.tg) > 1, Ut = interp1(A.tg, A.Ug, min(max(t,A.tg(1)),A.tg(end))); else, Ut = A.Ug; end
Vr = (Ut*A.vf).*A.wv - 0.5*(vx(:,1:3) + vx(:,4:6));
Vn = Vr - sum(Vr.*e,2).*e;
a = A.wv - (e*A.wv.').*e;  a = a./max(sqrt(sum(a.^2,2)), eps);
b = cross(e, a, 2);  sb = sign(b(:,3));  sb(sb == 0) = 1;  b = b.*sb;
Va = sum(Vn.*a,2);  Vb = sum(Vn.*b,2);  Vm = sqrt(Va.^2 + Vb.^2);
al = min(max(A.a0 + atan2(Vb, Va), A.tab(1)), A.tab(end));
CD = interp1(A.tab, A.cd, al);  CL = interp1(A.tab, A.cl, al);
q = 0.5*A.rho*A.D.*Le.*Vm;
Fe = q.*(CD.*(Va.*a + Vb.*b) + CL.*(-Vb.*a + Va.*b));
f = accumarray(reshape([I(:,1:3); I(:,4:6)],[],1), reshape(0.5*[Fe; Fe],[],1), [m.ndof+1, 1]);
f = f(2:end);
end
