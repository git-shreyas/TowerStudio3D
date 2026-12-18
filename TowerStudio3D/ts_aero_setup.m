function A = ts_aero_setup(m, gal, t)
%TS_AERO_SETUP  Data for ts_aero on the time grid t: wire bars of the types gal.apply ([phase earth] 0/1), iced
%   diameter of each run (m.wires.iced, from P.line.ice of the model), angle-of-attack table gal.coef = [alpha_deg CD CL],
%   reference wind speed U(t) at 10 m = gal.U (1 + gal.TI n(t)) with Kaimal turbulence n (unit std, fully coherent
%   along the line: conservative), ramped in over gal.tramp seconds; power-law profile exponent of P.wind.
W = m.P.wind;  bars = zeros(0,1);  D = zeros(0,1);
for r = 1:numel(m.wires)
    if gal.apply(m.wires(r).type)
        b = m.wires(r).bars(:);  bars = [bars; b];  D = [D; m.wires(r).iced*ones(numel(b),1)]; %#ok<AGROW>
    end
end
if isempty(bars), error('ts_aero_setup:none','No wires selected for galloping.'); end
c = sortrows(gal.coef, 1);
if size(c,1) < 2 || any(diff(c(:,1)) <= 0), error('ts_aero_setup:coef','The coefficient table needs >= 2 distinct angles.'); end
t = t(:).';
n = zeros(size(t));
if gal.TI > 0, n = ts_excitation('gust', t, 1, struct('seed',gal.seed,'V',max(gal.U,1))).'; end
ramp = sin(0.5*pi*min(t/max(gal.tramp,eps),1)).^2;
zm = 0.5*(m.Xi(bars,3) + m.Xj(bars,3));
phi = gal.dir*pi/180;
A = struct('bars',bars,'D',D,'tab',c(:,1)*pi/180,'cd',c(:,2),'cl',c(:,3),'a0',gal.alpha0*pi/180, ...
           'wv',[cos(phi) sin(phi) 0],'vf',(max(zm,2)/10).^W.expo,'rho',W.rho_air,'tg',t,'Ug',gal.U*ramp.*(1 + gal.TI*n));
end
