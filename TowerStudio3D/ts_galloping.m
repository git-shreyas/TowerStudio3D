function R = ts_galloping(P, opt)
%TS_GALLOPING  Galloping of iced wires on a line section (ts_line): the model is built with the galloping ice
%   (P.gal.ice), its gravity state is solved, and a nonlinear transient is run with the quasi-steady aerodynamic
%   forces of ts_aero (steady wind + turbulence, ramped in) on the wires selected by P.gal.apply, plus the drag of the
%   tower members (quasi-static pattern scaled by (U(t)/Vref)^2). Stress signals for fatigue are recorded every
%   opt.dtrec seconds (default 0.02 s). Damping: ts_line_damping (towers xi = P.dyn.xi, wires P.line.xi_c).
%   opt.nframes  stored animation frames (400);  opt.progress  function handle progress(fraction) (optional)
%   R: m (iced line model), G (gravity), out (ts_dynamic result incl. Rec / trec), A (aero data), F (fatigue map).
if nargin < 2, opt = struct(); end
gal = P.gal;  P.line.ice = gal.ice;  P.wind.dir = gal.dir;
m = ts_line(P);
G = ts_line_gravity(m);
if G.failed, error('ts_galloping:gravity','Gravity state of the iced line did not converge: %s', G.msg); end
[~,K0] = ts_assemble(G.u, m, G.st);
C = ts_line_damping(m, K0, P.dyn.xi, P.line.xi_c);
dt = gal.dt;  ns = round(gal.dur/dt);  t = (0:ns)*dt;
A = ts_aero_setup(m, gal, t);
L = ts_loads(m);
hist = (A.Ug/max(P.wind.Vref,eps)).^2;
F = ts_fat_setup(m);
rs = max(1, round(getf(opt,'dtrec',0.02)/dt));
stride = max(1, ceil(ns/getf(opt,'nframes',400)));
o = ts_dynamic(m, G.u, G.st, L.pg, L.pwt, hist, dt, struct('C',C,'aero',@(u,v,tt) ts_aero(u,v,tt,m,A), ...
    'rec',@(u,info) [info.N(F.bars); F.Sm*u],'recstride',rs,'store',true,'stride',stride,'progress',getf(opt,'progress',[])));
R = struct('m',m,'G',G,'out',o,'A',A,'F',F,'t',t,'P',P);
end

function v = getf(o, name, def)
if isfield(o,name) && ~isempty(o.(name)), v = o.(name); else, v = def; end
end
