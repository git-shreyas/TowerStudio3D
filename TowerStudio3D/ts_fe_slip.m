function [N, dN, z] = ts_fe_slip(d, dn, zn, q)
%TS_FE_SLIP  Force of a bolted connection against its slip d (the bolt-slip law of the bar model, ts_joint_step,
%   without the bar in series), for the connectors of the FE model (ts_fe_link):
%       N = alpha kj d + (1 - alpha) Fy z + Fbear(d)
%   z: hysteretic variable of friction slip (Bouc-Wen, beta = gamma = 1/2, exponent q.nbw > 0; Dahl with exponent
%   -q.nbw if q.nbw < 0), integrated implicitly from the committed state (dn, zn) to d in sub-steps of at most
%   q.sub slip displacements dy = Fy/kj; Fbear: hole bearing after the clearance q.gap (smoothed ramp, stiffness q.kbr).
%   d, dn, zn and q.kj, q.Fy, q.gap, q.kbr are column vectors; q.alpha, q.nbw, q.eps_s, q.sub scalars.
%   dN = dN/dd is the consistent tangent through all sub-steps.
dy = q.Fy./q.kj;
n = min(600, max(1, ceil(abs(d - dn)./(q.sub*dy))));
z = zn;  dzd = zeros(size(d));  dp = dn;
for k = 1:max(n)
    a = n >= k;
    if ~any(a), break; end
    dk = dn(a) + (d(a) - dn(a))*k./n(a);
    qd = (dk - dp(a))./dy(a);
    zk = z(a);  z0 = zk;
    for it = 1:50
        [h, hz] = hfun(zk, qd, q);
        R = zk - z0 - qd.*h;  J = 1 - qd.*hz;
        dzk = R./J;  zk = zk - dzk;
        if all(abs(dzk) < 1e-13), break; end
    end
    [h, hz, hq] = hfun(zk, qd, q);
    J = 1 - qd.*hz;  G = (h + qd.*hq)./dy(a);
    dzd(a) = (dzd(a) + G./n(a))./J;
    z(a) = zk;  dp(a) = dk;
end
w0 = 0.1*q.gap + 1e-9;
x1 = d - q.gap;  x2 = -d - q.gap;  s1 = sqrt(x1.^2 + w0.^2);  s2 = sqrt(x2.^2 + w0.^2);
Fb = q.kbr.*(0.5*(x1 + s1) - 0.5*(x2 + s2));
dFb = q.kbr.*(0.5*(1 + x1./s1) + 0.5*(1 + x2./s2));
N = q.alpha*q.kj.*d + (1 - q.alpha)*q.Fy.*z + Fb;
dN = q.alpha*q.kj + (1 - q.alpha)*q.Fy.*dzd + dFb;
end

function [h, hz, hq] = hfun(z, qd, q)
% evolution function h(z, qd) of dz = qd h and its derivatives in z and in qd
es = q.eps_s;
if q.nbw > 0
    w = qd.*z;  sq = sqrt(w.^2 + es^2);  s = w./sq;  ds = es^2./sq.^3;      % ds = d s / d w
    az = abs(z);  pz = az.^q.nbw;  dpz = q.nbw*az.^(q.nbw - 1).*sign(z);
    h = 1 - pz.*(0.5*s + 0.5);
    hz = -dpz.*(0.5*s + 0.5) - pz.*0.5.*ds.*qd;
    hq = -pz.*0.5.*ds.*z;
else
    ii = -q.nbw;  sq = sqrt(qd.^2 + es^2);  s = qd./sq;  ds = es^2./sq.^3;
    base = max(1 - z.*s, 0);
    if ii == 1, bp = ones(size(z)); else, bp = base.^(ii - 1); end
    h = base.*bp;  hz = -ii*s.*bp;  hq = -ii*z.*ds.*bp;
end
end
