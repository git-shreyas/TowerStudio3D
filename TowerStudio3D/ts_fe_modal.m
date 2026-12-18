function R = ts_fe_modal(fe, K, nm)
%TS_FE_MODAL  Natural frequencies and mass-normalised modes of a fibre-beam model with the lumped mass fe.M
%   (translational and isotropic rotary inertia). K: tangent at the state of interest (e.g. under gravity),
%   symmetrised here. Returns R.f [Hz] (nm x 1), R.Phi (ndof x nm), R.mass_x/y/z effective modal mass fractions.
n = fe.ndof;  nm = min(nm, n-2);  Mi = 1./sqrt(fe.M);
if n <= 2500
    A = full(K).*(Mi*Mi.');  A = 0.5*(A + A.');
    [V, D] = eig(A);  [w2, o] = sort(real(diag(D)));  V = V(:,o(1:nm));  w2 = w2(1:nm);
else
    Di = spdiags(Mi, 0, n, n);  A = Di*K*Di;  A = 0.5*(A + A.');
    if exist('OCTAVE_VERSION','builtin') > 0, sig = 'sm'; else, sig = 'smallestabs'; end
    [V, D] = eigs(A, nm, sig);  [w2, o] = sort(real(diag(D)));  V = V(:,o);
end
Phi = V.*Mi;
R.f = sqrt(max(w2,0))/(2*pi);  R.Phi = Phi;
for q = 1:3
    r = double(fe.dofq == q);  mf = (Phi.'*(fe.M.*r)).^2/sum(fe.M.*r);
    R.(['mass_' char('w' + q)]) = mf;
end
end
