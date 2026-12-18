function B = ts_fe_buckle(fe, p, nm, p0)
%TS_FE_BUCKLE  Linear (eigenvalue) buckling of a fibre-beam model: (K0 + lam Ks) phi = 0.
%   K0 is the elastic stiffness of the undeformed model and Ks the initial-stress (geometric) stiffness of the
%   member forces of the linear solution under the load p, so lam(1) is the factor on p at which the perfect,
%   elastic structure first buckles (the classical eigenvalue buckling analysis of FE packages).
%   p0 (optional): permanent loads held at factor 1: (K0 + Ks(p0) + lam Ks(p)) phi = 0, so lam is the factor on p
%   alone (e.g. wind with gravity in place).
%   Returns B.lam (nm x 1, ascending, positive only), B.phi (ndof x nm, largest translation = 1), B.u1 (linear
%   displacements under p) and B.fl (local element forces of the linear solution).
if nargin < 3, nm = 6; end
if nargin < 4, p0 = []; end
S0 = ts_fe_state(fe);  n = fe.ndof;  ne = fe.ne;
[~, K0, ~, o0] = ts_fe_asm(fe, S0);
u1 = K0 \ p;
de = zeros(12, ne);  de(fe.fmask) = u1(fe.edof(fe.fmask));
pl = reshape(sum(o0.B.*reshape(de,1,12,ne),2), 7, ne);
fl = reshape(sum(o0.Kl.*reshape(pl,1,7,ne),2), 7, ne);
[~, Ks] = ts_fe_asm(fe, S0, linkf(fe, o0, u1, struct('fl', fl)));
Ks = 0.5*(Ks + Ks.');  K0 = 0.5*(K0 + K0.');  A = -Ks;
if ~isempty(p0) && any(p0)
    u0 = K0 \ p0;  de(fe.fmask) = u0(fe.edof(fe.fmask));
    pl0 = reshape(sum(o0.B.*reshape(de,1,12,ne),2), 7, ne);  fl0 = reshape(sum(o0.Kl.*reshape(pl0,1,7,ne),2), 7, ne);
    [~, K00] = ts_fe_asm(fe, S0, linkf(fe, o0, u0, struct('fl', fl0)));  K0 = K0 + 0.5*(K00 + K00.');
end
nm = min(nm, n-2);
if n <= 1500
    [L, flag] = chol(full(K0), 'lower');
    if flag ~= 0, error('ts_fe_buckle:K0','Stiffness not positive definite (mechanism, or the permanent loads alone buckle the structure).'); end
    C = L \ (full(A) / L.');  C = 0.5*(C + C.');
    [V, D] = eig(C);  mu = diag(D);  [mu, o] = sort(mu, 'descend');  V = L.' \ V(:,o);
else
    [Rc, flag, pm] = chol(K0, 'vector');
    if flag ~= 0, error('ts_fe_buckle:K0','Stiffness not positive definite (mechanism, or the permanent loads alone buckle the structure).'); end
    Ap = A(pm,pm);  fun = @(x) Rc.' \ (Ap*(Rc \ x));
    oo = struct('issym', true, 'isreal', true, 'tol', 1e-10, 'maxit', 500);
    if exist('OCTAVE_VERSION','builtin') > 0, sig = 'la'; else, sig = 'largestreal'; end
    [V, D] = eigs(fun, n, min(2*nm, n-2), sig, oo);
    mu = diag(D);  [mu, o] = sort(mu, 'descend');  V = Rc \ V(:,o);  V(pm,:) = V;
end
pos = mu > 0;  mu = mu(pos);  V = V(:,pos);
k = min(nm, numel(mu));
lam = 1./mu(1:k);  phi = V(:,1:k);
tr = fe.dofq <= 3;
for j = 1:k
    [~, i] = max(abs(phi(:,j)).*tr);  phi(:,j) = phi(:,j)/phi(i,j);
end
B = struct('lam', lam, 'phi', phi, 'u1', u1, 'fl', fl);
end

function g = linkf(fe, o0, u, g)
% axial forces of the link elements (connectors, trusses) in the linear solution u, for their initial-stress stiffness
if ~isfield(o0,'link'), return; end
ol = o0.link;  ut = zeros(fe.nn,3);
for q = 1:3, d = fe.dof(:,q);  ok = d > 0;  ut(ok,q) = u(d(ok)); end
if isfield(ol,'ca')
    du = (ut(fe.cn.E,:) - ut(fe.cn.J,:)).';
    g.cN = ol.ck0.*sum(ol.ca.*du,1).';
end
if isfield(ol,'te')
    du = (ut(fe.tr.n2,:) - ut(fe.tr.n1,:)).';
    g.tN = ol.tk.*sum(ol.te.*du,1).';                  % increment only: K0 already has the prestress at S0
end
end
