function [Nb,kbt] = ts_clamp(trial,Nt,Nc,hk,kb)
%TS_CLAMP  Bilinear perfectly-plastic axial law with small hardening slope hk*kb beyond the capacities.
%   trial = kb*(elongation - plastic elongation);  Nt, Nc = tension / compression capacity (positive numbers, may be Inf).
Nb = trial;  kbt = kb;
up = trial > Nt;   Nb(up) = Nt(up) + hk*(trial(up)-Nt(up));      kbt(up) = hk*kb(up);
lo = trial < -Nc;  Nb(lo) = -Nc(lo) + hk*(trial(lo)+Nc(lo));     kbt(lo) = hk*kb(lo);
end
