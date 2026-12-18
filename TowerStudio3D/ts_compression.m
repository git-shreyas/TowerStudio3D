function [Fa, KLr, Lr, Fcr] = ts_compression(L, rv, wt, isleg, ecc, restr, fy, E, rule)
%TS_COMPRESSION  Compressive strength (stress) of lattice-tower members, vectorised over bars.
%   L      unbraced length [m] (= L_ub/L factor x bar length);  rv  minor principal radius [m]
%   wt     flat width/thickness of the angle leg (0 = no local-buckling check)
%   isleg  true for leg members;  ecc  end eccentricity (0 concentric, 1 one end, 2 both ends; L/r <= 120)
%   restr  rotational end restraint (0 none, 1 one end, 2 both ends; L/r > 120)
%   rule   'ASCE10' (default): ASCE 10-15 style -- effective slenderness curves for single angles, local
%          buckling of the angle leg (w/t), column curve Fa = [1 - (KL/r / Cc)^2 / 2] Fcr or pi^2 E/(KL/r)^2.
%          'AISC': KL/r = L/r with the AISC 360 E3 column curve, no eccentricity / local-buckling terms.
%   Indicative implementation for analysis; not a substitute for a code check by an engineer.
if nargin < 9 || isempty(rule), rule = 'ASCE10'; end
n = numel(L);  ex = @(v) v(:).*ones(n,1);
L = L(:);  rv = ex(rv);  wt = ex(wt);  isleg = logical(ex(isleg));  ecc = ex(ecc);  restr = ex(restr);
Lr = L./rv;  fyM = fy/1e6;
if strcmpi(rule,'AISC')
    KLr = Lr;  Fcr = fy*ones(n,1);
    Fe = pi^2*E./KLr.^2;  ratio = fy./Fe;
    Fa = fy*0.658.^ratio;  hi = ratio > 2.25;  Fa(hi) = 0.877*Fe(hi);
    return
end
% effective slenderness
KLr = Lr;
lo = Lr <= 120 & ~isleg;
KLr(lo & ecc == 1) = 30 + 0.75*Lr(lo & ecc == 1);
KLr(lo & ecc >= 2) = 60 + 0.50*Lr(lo & ecc >= 2);
hiL = Lr > 120 & ~isleg;
KLr(hiL & restr == 1) = 28.6 + 0.762*Lr(hiL & restr == 1);
KLr(hiL & restr >= 2) = 46.2 + 0.615*Lr(hiL & restr >= 2);
% local buckling of the angle leg (limits 80/sqrt(Fy) and 144/sqrt(Fy) with Fy in ksi)
wl = 80/sqrt(fyM/6.894757);  wu = 144/sqrt(fyM/6.894757);
Fcr = fy*ones(n,1);
k1 = wt > wl & wt <= wu;  Fcr(k1) = (1.677 - 0.677*wt(k1)/wl)*fy;
k2 = wt > wu;             Fcr(k2) = 0.0332*pi^2*E./wt(k2).^2;
Cc = pi*sqrt(2*E./Fcr);
Fa = pi^2*E./KLr.^2;
el = KLr <= Cc;  Fa(el) = (1 - 0.5*(KLr(el)./Cc(el)).^2).*Fcr(el);
end
