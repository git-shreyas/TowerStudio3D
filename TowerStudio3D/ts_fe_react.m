function [Fn, Rb] = ts_fe_react(fe, S)
%TS_FE_REACT  Element end forces summed at every node (Fn, nn x 6: [Fx Fy Fz Mx My Mz], global) at state S, and the
%   support reactions Rb (nb x 7: [node Fx Fy Fz Mx My Mz]) at the joints with fixed or sprung DOFs: the force of the
%   ground on the tower (+z under gravity).
fg = ts_fe_elem(fe, S.U, S.R, S.st);
nn = fe.nn;  Fn = zeros(nn,6);
for c = 1:6
    Fn(:,c) = accumarray(fe.el.n1, fg(c,:).', [nn 1]) + accumarray(fe.el.n2, fg(6+c,:).', [nn 1]);
end
if (isfield(fe,'cn') && ~isempty(fe.cn)) || (isfield(fe,'tr') && ~isempty(fe.tr))   % link elements
    [~, ~, ~, ol] = ts_fe_link(fe, S);
    if isfield(ol,'gc')
        J = fe.cn.J;  E = fe.cn.E;
        for c = 1:3
            Fn(:,c) = Fn(:,c) + accumarray(E, ol.gc(c,:).', [nn 1]) - accumarray(J, ol.gc(c,:).', [nn 1]);
            Fn(:,3+c) = Fn(:,3+c) + accumarray(J, ol.mc(c,:).', [nn 1]);
        end
    end
    if isfield(ol,'gt')
        for c = 1:3
            Fn(:,c) = Fn(:,c) + accumarray(fe.tr.n2, ol.gt(c,:).', [nn 1]) - accumarray(fe.tr.n1, ol.gt(c,:).', [nn 1]);
        end
    end
end
% reactions act only on the fixed components (and the sprung translations) of a joint: wire nodes have fixed
% rotations but free translations, and a bolted member end shares the fixed rotations of its support joint
fx = fe.dof(1:fe.nj,:) == 0;  fx(:,1:3) = fx(:,1:3) | fe.D.kspr ~= 0;
sup = find(any(fx, 2) & any(abs(Fn(1:fe.nj,:)) > 0, 2));
Rb = [sup, Fn(sup,:).*fx(sup,:)];
end
