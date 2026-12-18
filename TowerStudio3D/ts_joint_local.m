function [N,dN,dj,z,dp] = ts_joint_local(delta,dl,djn,zn,dpn,q,hk,alpha,nbw,eps_s,sub)
%TS_JOINT_LOCAL  Sub-stepped local operator (vectorised over bolted bars, per-bar sub-step counts).
dy = q.Fy./q.kj;
dmin = min(dy, min(q.Nt,q.Nc)./q.kb);               % smallest "yield displacement" of the series pair
nsub = max(1, ceil(abs(delta-dl)./(sub*dmin)));
nsub = min(nsub,600);
dj = djn;  z = zn;  dp = dpn;  N = zeros(size(delta));  dN = q.kb;
for k = 1:max(nsub)
    act = (nsub >= k);
    qa = struct('kb',q.kb(act),'kj',q.kj(act),'Fy',q.Fy(act),'gap',q.gap(act),'kbr',q.kbr(act),'Nt',q.Nt(act),'Nc',q.Nc(act));
    dk = dl(act) + (delta(act)-dl(act)).*k./nsub(act);
    [Nk,dNk,djk,zk,dpk] = ts_joint_step(dk,dj(act),z(act),dp(act),qa,hk,alpha,nbw,eps_s);
    N(act) = Nk;  dN(act) = dNk;  dj(act) = djk;  z(act) = zk;  dp(act) = dpk;
end
end
