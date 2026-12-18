function varargout = ts_is802(op, varargin)
%TS_IS802  Wind data of IS 802 (Part 1/Sec 1) for transmission line towers, as printed in the 1995 edition (clauses
%   8 and 9, Tables 2, 3, 5, 6 and 7): Vd = VR k1 k2, Pd = 0.6 Vd^2, Fwt = Pd Cdt Ae GT, Fwc = Pd Cdc L d Gc,
%   Fwi = Cdi Pd Ai Gi. The 2015 edition was not available to check them: verify against the governing edition.
%   [Vd, info] = ts_is802('Vd', Vb, level, terrain)   design wind speed (m/s) at 10 m: Vd = Vb/K0 x k1 x k2 with
%       K0 = 1.375 (8.2), k1 the risk coefficient of the wind zone and reliability level (Table 2), k2 the terrain
%       roughness coefficient (Table 3). Vb: basic wind speed of the zone, 33 39 44 47 50 55 m/s (zones 1-6);
%       level 1 (50-year return period), 2 (150) or 3 (500); terrain category 1, 2 or 3.
%       info: zone, k1, k2, VR, Vd, Pd = 0.6 Vd^2 (N/m^2, 8.4).
%   GT  = ts_is802('GT', terrain, z)          gust response factor of towers and insulators at height z (m), Table 6
%   Gc  = ts_is802('Gc', terrain, z, span)    gust response factor of conductors and earthwires, Table 7: z = average
%       height of the wire (clamp height less 2/3 of the sag at minimum temperature, no wind), span = ruling span (m)
%   Cdt = ts_is802('Cdt', chi)                drag coefficient of a tower panel of solidity ratio chi, Table 5
%   Cdc = ts_is802('Cdc', type)               wire drag coefficient: 1.0 conductor (type 1), 1.2 earthwire (type 2)
%   Tables are interpolated linearly (as their notes allow) and held constant beyond their first and last rows.
switch lower(op)
    case 'vd'
        Vb = varargin{1};  lev = round(varargin{2});  ter = round(varargin{3});
        zv = [33 39 44 47 50 55];
        zone = find(abs(zv - Vb) < 1e-9, 1);
        if isempty(zone)
            error('ts_is802:Vb','Vb = %g m/s is not a wind-zone speed of IS 802 (33 39 44 47 50 55 m/s).', Vb);
        end
        K1 = [1.00 1.00 1.00 1.00 1.00 1.00;                 % Table 2, reliability level 1
              1.08 1.10 1.11 1.12 1.13 1.14;                 % level 2
              1.17 1.22 1.25 1.27 1.28 1.30];                % level 3
        K2 = [1.08 1.00 0.85];                               % Table 3, terrain categories 1-3
        if lev < 1 || lev > 3, error('ts_is802:level','Reliability level must be 1, 2 or 3.'); end
        if ter < 1 || ter > 3, error('ts_is802:terrain','Terrain category must be 1, 2 or 3.'); end
        k1 = K1(lev, zone);  k2 = K2(ter);  VR = Vb/1.375;  Vd = VR*k1*k2;
        varargout = {Vd, struct('zone',zone,'Vb',Vb,'level',lev,'terrain',ter,'K0',1.375,'k1',k1,'k2',k2, ...
                                'VR',VR,'Vd',Vd,'Pd',0.6*Vd^2)};
    case 'gt'
        ter = terr(varargin{1});  z = varargin{2};
        zt = [10 20 30 40 50 60 70 80];
        T = [1.70 1.85 1.96 2.07 2.13 2.20 2.26 2.31;        % Table 6, terrain category 1
             1.92 2.20 2.30 2.40 2.48 2.55 2.63 2.69;        % 2
             2.55 2.82 2.98 3.12 3.24 3.34 3.46 3.58];       % 3
        varargout = {interp1(zt, T(ter,:), min(max(z, zt(1)), zt(end)), 'linear')};
    case 'gc'
        ter = terr(varargin{1});  z = varargin{2};  L = varargin{3};
        zt = [10 20 40 60 80];  st = [200 300 400 500 600 700 800];
        G = cat(3, ...
            [1.70 1.65 1.60 1.56 1.53 1.50 1.47;              % Table 7, terrain category 1 (rows: height)
             1.90 1.87 1.83 1.79 1.75 1.70 1.66;
             2.10 2.04 2.00 1.95 1.90 1.85 1.80;
             2.24 2.18 2.12 2.07 2.02 1.96 1.90;
             2.35 2.25 2.18 2.13 2.10 2.06 2.03], ...
            [1.83 1.78 1.73 1.69 1.65 1.60 1.55;              % terrain category 2
             2.12 2.04 1.95 1.88 1.84 1.80 1.80;
             2.34 2.27 2.20 2.13 2.08 2.05 2.02;
             2.55 2.46 2.37 2.28 2.23 2.20 2.17;
             2.69 2.56 2.48 2.41 2.36 2.32 2.28], ...
            [2.05 1.98 1.93 1.88 1.83 1.77 1.73;              % terrain category 3
             2.44 2.35 2.25 2.15 2.10 2.06 2.03;
             2.76 2.67 2.58 2.49 2.42 2.38 2.34;
             2.97 2.87 2.77 2.67 2.60 2.56 2.52;
             3.19 3.04 2.93 2.85 2.78 2.73 2.69]);
        Gt = G(:,:,ter);
        zc = min(max(z, zt(1)), zt(end));  Lc = min(max(L, st(1)), st(end));
        out = zeros(size(zc));
        for i = 1:numel(zc)
            col = interp1(zt, Gt, zc(i), 'linear');              % row of the span columns at this height
            out(i) = interp1(st, col, Lc(min(i, numel(Lc))), 'linear');
        end
        varargout = {out};
    case 'cdt'
        chi = varargin{1};
        ct = [0.05 0.1 0.2 0.3 0.4 0.5];  cv = [3.6 3.4 2.9 2.5 2.2 2.0];   % Table 5
        varargout = {interp1(ct, cv, min(max(chi, ct(1)), ct(end)), 'linear')};
    case 'cdc'
        ty = varargin{1};  c = ones(size(ty));  c(ty == 2) = 1.2;
        varargout = {c};
    otherwise
        error('ts_is802:op','Unknown operation "%s" (Vd, GT, Gc, Cdt, Cdc).', op);
end
end

function t = terr(t)
t = round(t);
if t < 1 || t > 3, error('ts_is802:terrain','Terrain category must be 1, 2 or 3.'); end
end
