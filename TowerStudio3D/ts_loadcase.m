function [p, info] = ts_loadcase(m, C)
%TS_LOADCASE  Load vector p (ndof x 1, N) of one primary load case C = struct('name',..,'type',..,'p',[p1 p2 p3 p4])
%   for a single tower (ts_build) or a line section (ts_line). Types and parameters (0 = default where noted):
%     self    self-weight of the tower(s): steel x connection factor, arm and peak hardware
%     wires   vertical weight of the wires: single tower w x weight span at each attachment (+ suspension insulator
%             weight); line section: the weight of the wire and insulator bars
%     ice     ice on the wires: p1 radial ice on phase conductors (mm), p2 on earthwires (mm), p3 density (kg/m^3,
%             0 -> P.line.rho_ice). Single tower: on the weight span; line section: on every wire bar
%     windT   wind on the tower members: p1 V10 (m/s), p2 direction theta (deg from x = normal to the line; 90 = along
%             the line), p3 gust factor on the pressure (0 -> 1), p4 method:
%               0  member drag (P.wind.Cd x shielding factor, component normal to each member)
%               1  panel method, Cx = 3.96 (1 - 1.5 chi + chi^2)   (IEC 60826 form)
%               2  panel method, Cx = 4.0 chi^2 - 5.9 chi + 4.0     (ASCE 7 form for square lattice towers)
%               3  panel method of IS 802: pressure Pd = 0.6 V^2 (V = Vd, no height profile), Cx = Cdt of Table 5
%             panel method: chi = solidity of each body face panel, panel force
%               q G (1 + 0.2 sin^2 2theta) (A1 Cx(chi1) cos^2 theta + A2 Cx(chi2) sin^2 theta)  along the wind,
%             shared by the 8 panel corners; cross-arms and peak by member drag; plan bracing shielded (no wind)
%     windW   wind on the wires and insulators: p1 V10, p2 direction, p3 gust factor (0 -> 1), p4 radial ice (mm)
%             for the projected diameter. Single tower: q G Cdc (d + 2t) Lw cos^2 theta at each attachment (normal
%             to the line) + insulators q G 1.2 Di Li along the wind; line section: drag on every wire / insulator bar
%   IS 802 gust factors: when P.loads.code is 'IS802', P.loads.clim.terrain is 1, 2 or 3 and the gust factor p3 of a
%     windT or windW case is 0, the gust factors come from the tables of IS 802 (Part 1/Sec 1) (ts_is802) and the
%     pressure is Pd = 0.6 V^2 at every height (V = design speed Vd):
%       tower      GT of Table 6 at the mid-height of each panel (member drag: of each member)
%       wires      Fwc = Pd Cdc (d + 2t) Lw Gc cos^2 theta: Cdc 1.0 conductor, 1.2 earthwire; Gc of Table 7 at the
%                  average wire height = clamp height (attachment - insulator length) - 2/3 sag, sag = w Lw^2/(8 H) with
%                  H the larger of the attachment tension and P.line.H; ruling span = wind span Lw. Line section: Gc
%                  at the height of each wire bar, ruling span P.line.span
%       insulators Fwi = 1.2 Pd (0.5 Di Li) Gi, Gi of Table 6 at the attachment height
%     info.is802 then lists the factors used (towers: panel rows [panel z chi1 chi2 Cx1 Cx2 GT q F]; wires: rows
%     [attachment type zatt zclamp sag zavg Lw Gc Cdc Fwc Gi Fwi], N and m).
%     broken  broken wire: p1 attachment (index into m.attach, 0 = all), p2 fraction of the maximum tension for
%             phase conductors, p3 for earthwires, p4 direction of the unbalanced pull (+1 = +y, -1 = -y).
%             Single tower: longitudinal force at the attachment (tension: arm table 'T break' or P.cap.T, else
%             P.line.H). Line section: info.cut = [wire span] rows; the span on the side opposite to the pull is cut
%             and the residual load follows from the model (insulator swing, tower and wire flexibility)
%     angle   line deviation: p1 angle (deg; its sign gives the direction along x), p2 fraction of the tension
%             (0 -> 1): transverse 2 T sin(angle/2) at each attachment (single tower only)
%     cm      construction / maintenance: p1 vertical load (N, downward) at attachment p2 (0 = all)
%     windA   wind on the antennas, mounts and platforms of P.appur (ts_appur): p1 V10 (m/s), p2 direction (deg), p3 gust
%             factor (0 -> 1; IS 802 tables: GT of Table 6 at the height of each item, as windT), p4 pressure: 3 = IS 802
%             Pd = 0.6 V^2 G at every height, else the power-law q of P.wind (as windT). Force of a row q G Ca A n along
%             the wind at its height z, on the four leg corners of the levels around z (ts_appur 'spread'). The weight
%             of the items is in type self (lumped masses). info.appur = rows [z q F] (m, Pa, N). Line section: on
%             every tower
%     live    live load of P.appur (column live, kg: people and tools on platforms), downward, at the level corners
%             (line section: on every tower)
%     point   p1 node (single-tower numbering; line section: that node of the middle tower), [p2 p3 p4] = [Fx Fy Fz] N
%     nodal   joint loads C.tab = [joint Fx Fy Fz] rows (N), any number of joints (STAAD JOINT LOAD); p1 = rows
%   q = 1/2 rho_air (V10 (z/10)^expo)^2 x gust factor, with rho_air and expo of P.wind.
%   info.skip = true when the case does not apply to this model (info.msg says why).
P = m.P;  n = m.ndof;  g = 9.81;  p = zeros(n,1);  info = struct('skip',false,'msg','','cut',zeros(0,2));
isline = isfield(m,'isline') && m.isline;
pr = double(C.p(:).');  pr(end+1:4) = 0;  pr(isnan(pr)) = 0;
Wd = P.wind;  Ln = P.line;  Di = ts_getf(Ln,'Di',[0.25 0.25]);
if isline, m1 = m.tower;  kt = m.mtower;  noff = (kt-1)*m.nn1; else, m1 = m;  noff = 0; end
att = m1.attach;  na = numel(att);
qz = @(V, z, G) 0.5*Wd.rho_air*(V*(max(z,2)/10).^Wd.expo).^2*G;
ter = 0;                                                    % IS 802 terrain category (0: no IS 802 gust tables)
if isfield(P,'loads') && isfield(P.loads,'code') && strcmpi(P.loads.code, 'IS802') && isfield(P.loads,'clim')
    ter = round(ts_getf(P.loads.clim, 'terrain', 0));  if ter < 1 || ter > 3, ter = 0; end
end
    function add(node, q, F)
        dq = m.dofmap(node, q);
        if dq > 0, p(dq) = p(dq) + F; end
    end
    function a = pick(sel)
        if sel <= 0, a = 1:na; elseif sel <= na, a = round(sel); else, a = []; end
    end
    function T = tension(a)
        T = att(a).T;  if ~(T > 0), T = Ln.H(att(a).type); end
    end
switch lower(C.type)
    case 'self'
        z = m.dofq == 3;  p(z) = -g*m.Mtow(z);
    case 'wires'
        if isline
            z = m.dofq == 3;  p(z) = -g*(m.M(z) - m.Mtow(z));
        else
            for a = 1:na
                ty = att(a).type;  F = att(a).w*att(a).Lv;
                if Ln.Li(ty) > 0, F = F + g*Ln.mi(ty); end
                add(att(a).node, 3, -F);
            end
        end
    case 'ice'
        t = pr(1:2)/1e3;  rho = pr(3);  if rho <= 0, rho = Ln.rho_ice; end
        wi = @(d, ti) rho*g*pi*((d/2 + ti).^2 - (d/2).^2);
        if isline
            for e = find(m.grp == 6 | m.grp == 7).'
                Le = norm(m.Xj(e,:) - m.Xi(e,:));  F = wi(m.bw(e), t(m.grp(e)-5))*Le/2;
                add(m.conn(e,1), 3, -F);  add(m.conn(e,2), 3, -F);
            end
        else
            for a = 1:na, add(att(a).node, 3, -wi(att(a).d, t(att(a).type))*att(a).Lv); end
        end
    case 'windt'
        G = pr(3);  tb = G <= 0 && ter > 0;  if G <= 0, G = 1; end
        [p1, fb, det] = towerWind(m1, pr(1), pr(2), G, round(pr(4)), tb*ter);
        if fb, info.msg = 'panel method needs the tower levels (four leg corners per level); member drag used'; end
        if tb || round(pr(4)) == 3, info.is802 = struct('Pd', 0.6*pr(1)^2, 'terrain', tb*ter, 'panel', det); end
        if isline
            for k = 1:m.ntow, p((k-1)*m.nd1 + (1:m.nd1)) = p1; end
        else
            p = p1;
        end
    case 'windw'
        V = pr(1);  th = pr(2)*pi/180;  G = pr(3);  tb = G <= 0 && ter > 0;  if G <= 0, G = 1; end;  t = pr(4)/1e3;
        Pd = 0.6*V^2;
        if isline
            cb = find(m.iscab);  D = m.bw(cb);  wire = m.grp(cb) ~= 8;  D(wire) = D(wire) + 2*t;
            if tb                                             % IS 802: Gc at each wire bar, Gi + 50 % area on insulators
                zb = 0.5*(m.Xi(cb,3) + m.Xj(cb,3));  ins = ~wire;  Gb = zeros(numel(cb),1);
                if any(wire), Gb(wire) = ts_is802('Gc', ter, zb(wire), Ln.span); end
                if any(ins), Gb(ins) = ts_is802('GT', ter, zb(ins)); end
                cd = ts_is802('Cdc', m.grp(cb) - 5);  cd(ins) = 1.2*0.5;   % groups 6 / 7 = phase / earth wire
                qv = Pd*Gb;
                p = memberDrag(m, cb, @(z) qv, pr(2), cd, ones(numel(cb),1), D);
                info.is802 = struct('Pd', Pd, 'terrain', ter, 'wire', zeros(0,12));
            else
                p = memberDrag(m, cb, @(z) qz(V, z, G), pr(2), m.cdbar(cb), ones(numel(cb),1), D);
            end
        elseif tb
            det = zeros(na, 12);
            for a = 1:na
                nd = att(a).node;  ty = att(a).type;  za = m.X(nd,3);  Li = Ln.Li(ty);  zc = za - Li;
                L = att(a).Lw;  H = max(tension(a), Ln.H(ty));  sag = att(a).w*L^2/(8*H);  zav = zc - 2/3*sag;
                Gcw = ts_is802('Gc', ter, zav, L);  Cdc = ts_is802('Cdc', ty);
                Fw = Pd*Cdc*(att(a).d + 2*t)*L*Gcw;
                add(nd, 1, Fw*cos(th)*abs(cos(th)));
                Gi = 0;  Fi = 0;
                if Li > 0
                    Gi = ts_is802('GT', ter, za);  Fi = 1.2*Pd*0.5*Di(ty)*Li*Gi;
                    add(nd, 1, Fi*cos(th));  add(nd, 2, Fi*sin(th));
                end
                det(a,:) = [a ty za zc sag zav L Gcw Cdc Fw Gi Fi];
            end
            info.is802 = struct('Pd', Pd, 'terrain', ter, 'wire', det);
        else
            for a = 1:na
                nd = att(a).node;  q = qz(V, m.X(nd,3), G);  ty = att(a).type;
                add(nd, 1, q*Wd.Cdc*(att(a).d + 2*t)*att(a).Lw*cos(th)*abs(cos(th)));
                if Ln.Li(ty) > 0
                    Fi = q*1.2*Di(ty)*Ln.Li(ty);  add(nd, 1, Fi*cos(th));  add(nd, 2, Fi*sin(th));
                end
            end
        end
    case 'broken'
        sgn = sign(pr(4));  if sgn == 0, sgn = 1; end
        for a = pick(pr(1))
            fr = pr(2);  if att(a).type == 2, fr = pr(3); end
            if fr == 0, continue; end
            if isline
                if strcmp(m.ends,'deadend'), j = kt - 1 + (sgn < 0); else, j = kt + (sgn < 0); end
                if j >= 1 && j <= numel(m.wires(a).sbars)
                    info.cut(end+1,:) = [a j];
                else
                    info.msg = 'no span on that side of the middle tower';
                end
            else
                add(att(a).node, 2, sgn*fr*tension(a));
            end
        end
    case 'angle'
        if pr(1) == 0, return; end
        if isline
            info.skip = true;  info.msg = 'line deviation is a single-tower load case';  return
        end
        fr = pr(2);  if fr <= 0, fr = 1; end
        for a = 1:na, add(att(a).node, 1, 2*fr*tension(a)*sind(pr(1)/2)); end
    case 'cm'
        for a = pick(pr(2)), add(noff + att(a).node, 3, -pr(1)); end
    case 'nodal'
        T = ts_getf(C, 'tab', zeros(0,4));                 % joint loads [joint Fx Fy Fz] (N), e.g. from a STAAD file
        for r = 1:size(T,1)
            nd = round(T(r,1));
            if nd >= 1 && nd <= m1.nn, for q = 1:3, add(noff + nd, q, T(r,q+1)); end
            else, info.msg = sprintf('joint %d does not exist', nd); end
        end
    case {'winda', 'live'}
        AP = ts_appur('num', P);  p1 = zeros(m1.ndof, 1);  det = zeros(size(AP,1), 3);
        V = pr(1);  th = pr(2)*pi/180;  G = pr(3);  tb = G <= 0 && ter > 0;  if G <= 0, G = 1; end
        wind = strcmpi(C.type, 'winda');
        for r = 1:size(AP,1)
            z = AP(r,1);
            if wind
                if tb, q = 0.6*V^2*ts_is802('GT', ter, z);
                elseif round(pr(4)) == 3, q = 0.6*V^2*G;
                else, q = qz(V, z, G); end
                F = q*AP(r,5)*AP(r,4)*AP(r,2);  Fv = F*[cos(th) sin(th) 0];  det(r,:) = [z q F];
            else
                F = g*AP(r,2)*AP(r,6);  Fv = [0 0 -F];
            end
            if F == 0, continue; end
            [nda, wa] = ts_appur('spread', m1.X, m1.cornid, m1.axis0, z, wind);
            for j = 1:numel(nda)
                for q3 = 1:3
                    dq = m1.dofmap(nda(j), q3);
                    if dq > 0, p1(dq) = p1(dq) + wa(j)*Fv(q3); end
                end
            end
        end
        if wind, info.appur = det; end
        if isempty(AP), info.msg = 'no antennas or platforms in P.appur'; end
        if isline
            for k = 1:m.ntow, p((k-1)*m.nd1 + (1:m.nd1)) = p1; end
        else
            p = p1;
        end
    case 'point'
        nd = round(pr(1));
        if nd >= 1 && nd <= m1.nn
            for q = 1:3, add(noff + nd, q, pr(q+1)); end
        else
            info.skip = true;  info.msg = sprintf('node %d does not exist', nd);
        end
    otherwise
        error('ts_loadcase:type','Unknown load case type "%s".', C.type);
end
end

function [p, fb, det] = towerWind(m, V, thdeg, G, meth, ter)
% wind on the members of one tower (no wires); m = single-tower model. fb = true: the panel method was asked for but
% the model has no tower levels (free-form model without four leg corners per level): member drag instead.
% ter = 1..3: IS 802 pressure 0.6 V^2 with GT of Table 6 by height; meth 3 without ter: 0.6 V^2 G.
% det: panel rows [panel z chi1 chi2 Cx1 Cx2 gust q F] (panel methods)
W = m.P.wind;  th = thdeg*pi/180;  wv = [cos(th) sin(th) 0];  det = zeros(0,9);
if ter > 0
    qf = @(z) 0.6*V^2*ts_is802('GT', ter, z);  gf = @(z) ts_is802('GT', ter, z);
elseif meth == 3
    qf = @(z) 0.6*V^2*G*ones(size(z));  gf = @(z) G*ones(size(z));
else
    qf = @(z) 0.5*W.rho_air*(V*(max(z,2)/10).^W.expo).^2*G;  gf = @(z) G*ones(size(z));
end
tw = find(~m.iscab);
if isfield(m,'cornid'), cid = m.cornid; else, cid = reshape(1:4*m.nl, 4, m.nl).'; end
if isfield(m,'axis0'), ax0 = m.axis0; else, ax0 = [0 0 0]; end
fb = meth ~= 0 && size(cid,1) < 2;
if meth == 0 || fb
    sh = W.shield*ones(numel(tw),1);
    p = memberDrag(m, tw, qf, thdeg, W.Cd*ones(numel(tw),1), sh, m.bw(tw));
    return
end
np = m.np;  nl = m.nl;  c = @(l,k) cid(l,k);
body = tw(ismember(m.grp(tw), [1 2 3]) & m.pan(tw) >= 1 & m.pan(tw) <= np);
other = tw(~ismember(tw, body) & m.grp(tw) ~= 4);                    % arms, peak (plan bracing: shielded)
p = memberDrag(m, other, qf, thdeg, W.Cd*ones(numel(other),1), ones(numel(other),1), m.bw(other));
hx = m.X(c(1:nl,2),1) - ax0(1);  hy = m.X(c(1:nl,3),2) - ax0(2);
if meth == 1, Cx = @(x) 3.96*(1 - 1.5*x + x.^2);
elseif meth == 3, Cx = @(x) ts_is802('Cdt', x);
else, Cx = @(x) 4.0*x.^2 - 5.9*x + 4.0; end
for pn = 1:np
    A = zeros(1,4);
    for e = body(m.pan(body) == pn).'
        ev = m.Xj(e,:) - m.Xi(e,:);  Le = norm(ev);  ev = ev/Le;
        if m.grp(e) == 1                                    % a leg belongs to the faces on both sides
            d = 0.5*(m.Xi(e,1:2) + m.Xj(e,1:2)) - ax0(1:2);
            k = 1 + (d(1) > 0)*(1 + (d(2) > 0)) + (d(1) <= 0)*(3*(d(2) > 0));   % corner A B C D of its quadrant
            fs = [k, mod(k-2,4)+1];
        else
            fs = m.face(e);  fs = fs(fs > 0);
        end
        for f = fs
            ax = 1 + mod(f,2);                                  % faces 2, 4: normal x;  faces 1, 3: normal y
            A(f) = A(f) + m.bw(e)*Le*sqrt(max(0, 1 - ev(ax)^2));
        end
    end
    dz = m.LV(pn+1) - m.LV(pn);
    A1 = 0.5*(A(2) + A(4));  A2 = 0.5*(A(1) + A(3));
    chi1 = A1/((hy(pn) + hy(pn+1))*dz);  chi2 = A2/((hx(pn) + hx(pn+1))*dz);
    zm = 0.5*(m.LV(pn) + m.LV(pn+1));  q = qf(zm);
    F = q*(1 + 0.2*sin(2*th)^2)*(A1*Cx(chi1)*cos(th)^2 + A2*Cx(chi2)*sin(th)^2);
    det(end+1,:) = [pn zm chi1 chi2 Cx(chi1) Cx(chi2) gf(zm) q F];
    for nd = [c(pn,1:4) c(pn+1,1:4)]
        for qd = 1:2
            dq = m.dofmap(nd,qd);  if dq > 0, p(dq) = p(dq) + F*wv(qd)/8; end
        end
    end
end
end

function p = memberDrag(m, bars, qf, thdeg, cd, sh, bw)
% drag of the wind component normal to each bar: q(z) Cd sh (bw L) sin^2(angle), split to both ends; qf(z) = pressure
% (N/m^2, gust included) at the bar mid-heights z (column), e.g. 1/2 rho (V (z/10)^expo)^2 G
p = zeros(m.ndof,1);
if isempty(bars), return; end
th = thdeg*pi/180;  wv = [cos(th) sin(th) 0];  bars = bars(:);
ev = m.Xj(bars,:) - m.Xi(bars,:);  Le = sqrt(sum(ev.^2,2));  e = ev./Le;
wp = wv - (e*wv.').*e;  awp = sqrt(sum(wp.^2,2));
z = 0.5*(m.Xi(bars,3) + m.Xj(bars,3));  qb = qf(z);
Fv = (cd(:).*sh(:).*bw(:).*Le.*qb(:).*awp).*wp;
for s = 1:2
    nd = m.conn(bars,s);
    for q = 1:3
        dq = m.dofmap(nd,q);  ok = dq > 0;
        if any(ok), p = p + accumarray(dq(ok), 0.5*Fv(ok,q), [m.ndof 1]); end
    end
end
end
