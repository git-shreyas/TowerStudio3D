function [N,dN,dj,z,dp] = ts_joint_step(delta,djn,zn,dpn,q,hk,alpha,nbw,eps_s)
%TS_JOINT_STEP  One implicit step of the bolted member: elastic-plastic bar in series with a bolt-slip joint.
%   Joint force Fj(dj,z) = alpha*kj*dj + (1-alpha)*Fy*z + Fbear(dj)  (friction slip, Bouc-Wen type, in parallel with
%   hole bearing after the clearance 'gap'). Bar force Nb = clamp(kb*(delta - dj - dp)). Series: Nb = Fj.
%   Unknowns (dj,z) by Newton:  R1 = Nb - Fj = 0 ,  R2 = z - zn - qd*h(z,qd) = 0 ,  qd = (dj-djn)/dy.
%   q: struct of vectors kb kj Fy gap kbr Nt Nc.   nbw > 0 Bouc-Wen exponent, nbw < 0 Dahl law with exponent -nbw.
%   With bearing off (kbr = 0) and no capacities (Nt = Nc = Inf) it equals ogpi_joint_step.
dy = q.Fy./q.kj;
dj = djn;  z = zn;  act = true(size(delta));
for it = 1:60
    [R1,R2,J11,J12,J21,J22] = local_res(delta,djn,zn,dpn,dj,z,q,hk,alpha,nbw,eps_s,dy);
    dt = J11.*J22 - J12.*J21;
    ddj = -(J22.*R1 - J12.*R2)./dt;
    dz  = -(-J21.*R1 + J11.*R2)./dt;
    dj(act) = dj(act) + ddj(act);  z(act) = z(act) + dz(act);
    conv = (abs(ddj) < 1e-12*dy + 1e-11*abs(dj)) & (abs(dz) < 1e-11);
    act = act & ~conv;
    if ~any(act), break; end
end
[~,~,J11,J12,J21,J22,Nb,kbt,trial] = local_res(delta,djn,zn,dpn,dj,z,q,hk,alpha,nbw,eps_s,dy);
dt = J11.*J22 - J12.*J21;
ddjdd = -(J22.*kbt)./dt;
N  = Nb;
dN = kbt.*(1.0-ddjdd);
dp = dpn + (trial-Nb)./q.kb;
end

function [R1,R2,J11,J12,J21,J22,Nb,kbt,trial] = local_res(delta,djn,zn,dpn,dj,z,q,hk,alpha,nbw,eps_s,dy)
qd = (dj-djn)./dy;
if nbw > 0                                   % Bouc-Wen friction type (beta = gamma = 1/2)
    w  = qd.*z;
    sq = sqrt(w.*w + eps_s*eps_s);
    s  = w./sq;
    ds = eps_s*eps_s./(sq.*sq.*sq);
    az = abs(z);
    pz = az.^nbw;
    h  = 1.0 - pz.*(0.5*s+0.5);
    dpz = nbw*az.^(nbw-1.0).*sign(z);
    dh_dz = -dpz.*(0.5*s+0.5) - pz.*0.5.*ds.*qd;
    dh_dd = -pz.*0.5.*ds.*z./dy;
else                                          % Dahl law: dz = q (1 - z sgn q)^i
    ii = -nbw;
    sq = sqrt(qd.*qd + eps_s*eps_s);
    s  = qd./sq;
    ds = eps_s*eps_s./(sq.*sq.*sq);
    base = max(1.0 - z.*s, 0.0);
    if ii == 1, bp = ones(size(z)); else, bp = base.^(ii-1.0); end
    h  = base.*bp;
    dh_dz = -ii*s.*bp;
    dh_dd = -ii*z.*ds.*bp./dy;
end
% hole bearing after the clearance (smoothed ramp, symmetric)
w0 = 0.1*q.gap + 1e-9;
x1 = dj - q.gap;  x2 = -dj - q.gap;
s1 = sqrt(x1.^2 + w0.^2);  s2 = sqrt(x2.^2 + w0.^2);
Fbr  = q.kbr.*(0.5*(x1+s1) - 0.5*(x2+s2));
dFbr = q.kbr.*(0.5*(1+x1./s1) + 0.5*(1+x2./s2));
trial = q.kb.*(delta - dj - dpn);
[Nb,kbt] = ts_clamp(trial,q.Nt,q.Nc,hk,q.kb);
R1 = Nb - (alpha*q.kj.*dj + (1.0-alpha)*q.Fy.*z + Fbr);
R2 = z - zn - qd.*h;
J11 = -kbt - alpha*q.kj - dFbr;
J12 = -(1.0-alpha)*q.Fy.*ones(size(z));
J21 = -h./dy - qd.*dh_dd;
J22 = 1.0 - qd.*dh_dz;
end
