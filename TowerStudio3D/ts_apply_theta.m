function m2 = ts_apply_theta(m, theta)
%TS_APPLY_THETA  Model with identification parameters theta = [ln s_c, ln s_b, ln kappa, ln Fy_scale, ln xi_scale]
%   (all relative to the nominal model; theta = 0 is the nominal tower).
%   s_c scales the axial (and beam bending) stiffness of un-bolted bars, s_b of bolted bars, kappa the joint stick stiffness,
%   Fy_scale the slip loads, xi_scale the Rayleigh damping ratio.
m2 = m;
s = exp(theta(1))*ones(m.nb,1);  s(m.isj) = exp(theta(2));
m2.kb = m.kb0.*s;  m2.kj = m.kj0*exp(theta(3));  m2.Fy = m.Fy0*exp(theta(4));
m2.xi = m.P.dyn.xi*exp(theta(5));
if isfield(m,'Kbc')                                       % bending stiffness of beam-columns scales with s_c / s_b
    m2.Kbend = exp(theta(1))*m.Kbc + exp(theta(2))*m.Kbb;  m2.KbR = exp(theta(1))*m.KbRc + exp(theta(2))*m.KbRb;
end
end
