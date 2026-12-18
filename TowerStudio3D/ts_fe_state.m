function S = ts_fe_state(fe, S, da)
%TS_FE_STATE  State of a fibre-beam model.
%   S = ts_fe_state(fe)         undeformed, virgin state: S.U (nn x 3) translations, S.R (3 x 3 x nn) rotations,
%                               S.st.ep / S.st.al (nf x 3 x ne) fibre plastic strain and back stress,
%                               S.st.cd / S.st.cz (connectors, ts_fe_link) slip and hysteretic variable
%   S = ts_fe_state(fe, S, da)  apply the DOF increment da: translations add, rotations compose on the left
%                               (R <- exp(skew(dw)) R, dw = spatial spin increment)
if nargin == 1
    nf = size(fe.el.yf,1);
    S = struct('U', zeros(fe.nn,3), 'R', repmat(eye(3),1,1,fe.nn), ...
               'st', struct('ep', zeros(nf,3,fe.ne), 'al', zeros(nf,3,fe.ne)));
    if isfield(fe,'cn') && ~isempty(fe.cn)                  % connectors: slip and hysteretic variable
        S.st.cz = zeros(numel(fe.cn.J),1);  S.st.cd = zeros(numel(fe.cn.J),1);
    end
    return
end
dz = [0; da(:)];
S.U = S.U + dz(fe.dof(:,1:3) + 1);
dw = dz(fe.dof(:,4:6) + 1);
rot = any(dw ~= 0, 2);
if any(rot)
    w = dw(rot,:).';  n = size(w,2);
    a = sqrt(sum(w.^2,1));  s = ones(1,n);  c = 0.5*ones(1,n);  big = a > 1e-8;
    s(big) = sin(a(big))./a(big);  c(big) = (1 - cos(a(big)))./a(big).^2;
    W = zeros(3,3,n);
    W(1,2,:) = -w(3,:);  W(1,3,:) = w(2,:);  W(2,1,:) = w(3,:);  W(2,3,:) = -w(1,:);  W(3,1,:) = -w(2,:);  W(3,2,:) = w(1,:);
    W2 = zeros(3,3,n);
    for k = 1:3, W2 = W2 + W(:,k,:).*W(k,:,:); end
    Q = repmat(eye(3),1,1,n) + reshape(s,1,1,n).*W + reshape(c,1,1,n).*W2;
    R0 = S.R(:,:,rot);  Rn = zeros(3,3,n);
    for k = 1:3, Rn = Rn + Q(:,k,:).*R0(k,:,:); end
    S.R(:,:,rot) = Rn;
end
end
