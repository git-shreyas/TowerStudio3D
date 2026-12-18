function a = ts_fe_dofvec(fe, S)
%TS_FE_DOFVEC  Total displacement vector (ndof x 1) of state S: translations, and rotation vectors log(R)
%   (axis times angle) on the rotational DOFs.
a = zeros(fe.ndof,1);
for q = 1:3, d = fe.dof(:,q);  ok = d > 0;  a(d(ok)) = S.U(ok,q); end
R = S.R;  n = size(R,3);
v = 0.5*[reshape(R(3,2,:) - R(2,3,:),1,n); reshape(R(1,3,:) - R(3,1,:),1,n); reshape(R(2,1,:) - R(1,2,:),1,n)];
s = sqrt(sum(v.^2,1));  c = 0.5*(reshape(R(1,1,:) + R(2,2,:) + R(3,3,:),1,n) - 1);
t = atan2(s, c);  f = ones(1,n);  big = s > 1e-7;  f(big) = t(big)./s(big);
th = (v.*f).';
for q = 4:6, d = fe.dof(:,q);  ok = d > 0;  a(d(ok)) = th(ok,q-3); end
end
