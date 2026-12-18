function [Kg, BT] = ts_beam_matrix(Xi, Xj, ey, E, G, Iz, Iy, Jt)
%TS_BEAM_MATRIX  Bending + torsion stiffness of a 3D Euler-Bernoulli beam element in global coordinates (12x12).
%   The axial stiffness is NOT included: the axial force of a beam-column comes from the exact (large-displacement)
%   bar formulation in ts_assemble, so the yield / buckling caps and bolted joints act on it. Bending and torsion are
%   linear elastic in the undeformed element frame (valid for the moderate rotations of a lattice tower).
%   Xi, Xj  end coordinates (1x3);  ey  local y axis (unit, normal to the element); ez = ex x ey
%   Iz = int (s.ey)^2 dA  (bending with displacement along ey),  Iy = int (s.ez)^2 dA,  Jt torsion constant
%   DOF order per node: [ux uy uz rx ry rz] (global).  BT = Kl*T maps global end displacements to local end forces
%   [N Vy Vz Mx My Mz] at node i and node j (N is zero here).
d = Xj(:).' - Xi(:).';  L = norm(d);  ex = d/L;
ey = ey(:).' - (ey(:).'*ex.')*ex;  ey = ey/norm(ey);  ez = cross(ex, ey);
Kl = zeros(12);
a = E*Iz/L^3;  i1 = [2 6 8 12];
Kl(i1,i1) = a*[12 6*L -12 6*L; 6*L 4*L^2 -6*L 2*L^2; -12 -6*L 12 -6*L; 6*L 2*L^2 -6*L 4*L^2];
b = E*Iy/L^3;  i2 = [3 5 9 11];
Kl(i2,i2) = b*[12 -6*L -12 -6*L; -6*L 4*L^2 6*L 2*L^2; -12 6*L 12 6*L; -6*L 2*L^2 6*L 4*L^2];
Kl([4 10],[4 10]) = G*Jt/L*[1 -1; -1 1];
R = [ex; ey; ez];  T = blkdiag(R,R,R,R);
BT = Kl*T;  Kg = T.'*BT;  Kg = 0.5*(Kg + Kg.');
end
