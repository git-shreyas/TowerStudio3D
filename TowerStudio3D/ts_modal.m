function R = ts_modal(m, K, nm)
%TS_MODAL  Natural frequencies, mass-normalised mode shapes and effective modal masses of (K,M).
%   K is the tangent stiffness at the state of interest (use the gravity state for the prestressed tower).
n = m.ndof;  nm = min(nm,n);  Mi = 1./sqrt(m.M);
if n <= 2500
    A = full(K).*(Mi*Mi.');  A = 0.5*(A+A.');
    [V,D] = eig(A);  [w2,o] = sort(real(diag(D)));  V = V(:,o(1:nm));
else                                                       % large (line) models: sparse shift-invert
    Di = spdiags(Mi,0,n,n);  A = Di*sparse(K)*Di;  A = 0.5*(A+A.');
    [V,D] = eigs(A, nm, 'smallestabs');  [w2,o] = sort(real(diag(D)));  V = V(:,o);
end
Phi = V.*Mi;                                          % M-orthonormal
f = sqrt(max(w2(1:nm),0))/(2*pi);
rx = double(m.dofq==1);  ry = double(m.dofq==2);  rz = double(m.dofq==3);
X = m.X(m.dofnode,:);  rt = zeros(n,1);  rt(m.dofq==1) = -X(m.dofq==1,2);  rt(m.dofq==2) = X(m.dofq==2,1);  rt(m.dofq==6) = 1;   % rigid twist about z (incl. nodal rotations)
R.f = f;  R.Phi = Phi;
R.mass_x = (Phi'*(m.M.*rx)).^2/sum(m.M.*rx);
R.mass_y = (Phi'*(m.M.*ry)).^2/sum(m.M.*ry);
R.mass_z = (Phi'*(m.M.*rz)).^2/sum(m.M.*rz);
R.mass_t = (Phi'*(m.M.*rt)).^2/sum(m.M.*rt.^2);
end
