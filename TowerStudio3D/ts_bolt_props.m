function B = ts_bolt_props(row, bolt)
%TS_BOLT_PROPS  Bolt-group properties for one member group (row of P.bolt.table) and global bolt constants.
%   row = [bolted d grade nb ns mu eta clearance t_plate fu_plate]
%   Indicative engineering formulas (EN 1993-1-8 style); verify against the governing standard before design use.
%     preload      T   = eta * 0.7 * fub * As            (eta = tightening ratio, ~0.2 snug ... 1 fully pretensioned)
%     slip load    Fy  = mu * ns * nb * T                (friction interface; the model's slip force)
%     bolt shear   Fv  = nb * ns * alphav * fub * As / 1.25
%     hole bearing Fb  = nb * 2.0 * fu * d * t / 1.25
%     stick k      kj  = nb * kstick ;  bearing k  kbr = nb * kbear ;  free slip travel gap = clearance/2
d = row(2); grade = row(3); nb = row(4); ns = row(5); mu = row(6); eta = row(7); cl = row(8); tp = row(9); fu = row(10);
dd = [12 16 20 22 24 27 30];  As = [84.3 157 245 303 353 459 561];            % tensile stress area, mm^2
[~,ix] = min(abs(dd-d));  Asb = As(ix)*1e-6;
gr = [4.6 5.6 6.8 8.8 10.9];  fb = [400 500 600 800 1000]*1e6;                % ultimate strength, Pa
[~,ig] = min(abs(gr-grade));  fub = fb(ig);
av = 0.6;  if abs(gr(ig)-6.8) < 1e-6 || abs(gr(ig)-10.9) < 1e-6, av = 0.5; end   % EN 1993-1-8 Table 3.4
T  = eta*0.7*fub*Asb;
B.preload = T;
B.As   = Asb;                                   % tensile stress area of one bolt [m^2]
B.Fy   = mu*ns*nb*T;
B.Fv   = nb*ns*av*fub*Asb/1.25;
B.Fb   = nb*2.0*(fu*1e6)*(d*1e-3)*(tp*1e-3)/1.25;
B.kj   = nb*bolt.kstick;
B.kbr  = nb*bolt.kbear;
B.gap  = 0.5*cl*1e-3;
end
