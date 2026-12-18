function T = ts_checks(m, Nmax, Nmin, DJmax, B)
%TS_CHECKS  Member and bolt-group check table from force envelopes (indicative, not a code check).
%   util_tension     = Nmax / (A fy)                 gross-section yield
%   util_net         = Nmax / (0.9 An fu)            net-section rupture of bolted angles (one hole)
%   util_compression = -Nmin / (Fa A)                Fa from ts_compression (ASCE 10 style angle rules or AISC E3)
%   slip_ratio       = max|N| / slip load;  util_bolt = max|N| / min(bolt shear, hole bearing)
%   util_NM          = axial term + My/My,el + Mz/Mz,el for beam-columns (B from ts_beam_env; linear, indicative)
%   Wires / insulators of a line model: util_tension = Nmax / rated tensile strength.
%   Slenderness: L/r and the effective KL/r are reported; limits 150 (legs), 200 (other members) are flagged.
gname = {'leg','horizontal','diagonal','plan','arm','conductor','earthwire','insulator'};
Nabs = max(abs(Nmax),abs(Nmin));
ut = max(Nmax,0)./m.Ntc;  uc = max(-Nmin,0)./m.Ncc;
if isfield(m,'Nu'), un = max(Nmax,0)./m.Nu; else, un = nan(m.nb,1); end
sr = nan(m.nb,1);  ub = nan(m.nb,1);  sl = nan(m.nb,1);
j = m.isj;
sr(j) = Nabs(j)./m.Fy(j);  ub(j) = Nabs(j)./min(m.Vcap(j),m.Bcap(j));  sl(j) = 1e3*DJmax(j);
if nargin < 5 || isempty(B), B = struct('My',nan(m.nb,1),'Mz',nan(m.nb,1),'Unm',nan(m.nb,1)); end
gov = max([ut un uc ub B.Unm],[],2);                       % max ignores NaN
etype = repmat({'bar'}, m.nb, 1);  if isfield(m,'isbeam'), etype(m.isbeam) = {'beam'}; end
if isfield(m,'iscab'), etype(m.iscab) = {'tension-only'}; end
if isfield(m,'secname'), sn = m.secname(:); else, sn = cellstr(num2str(m.area*1e4,'%.1f cm2')); end
if isfield(m,'Lr'), Lr = m.Lr; else, Lr = m.lam; end
lim = 200*ones(m.nb,1);  lim(m.grp == 1) = 150;
flag = repmat({''}, m.nb, 1);  flag(m.lam > lim) = {'KL/r > limit'};
T = table((1:m.nb).', m.conn(:,1), m.conn(:,2), gname(m.grp).', etype, m.pan, sn, round(m.L0,3), round(m.area*1e4,2), ...
    round(Lr), round(m.lam), round(Nmax/1e3,2), round(Nmin/1e3,2), round(m.Ncc/1e3,1), ...
    round(B.My/1e3,3), round(B.Mz/1e3,3), round(ut,3), round(un,3), round(uc,3), round(B.Unm,3), round(sr,3), round(ub,3), round(sl,3), round(gov,3), flag, ...
    'VariableNames',{'Bar','NodeI','NodeJ','Group','Element','Panel','Section','L_m','A_cm2','L_r','KL_r','Nmax_kN','Nmin_kN', ...
                     'Ncap_kN','My_kNm','Mz_kNm','Util_tension','Util_net','Util_compression','Util_NM','Slip_ratio','Util_bolt','Slip_mm', ...
                     'Util_governing','Note'});
end
