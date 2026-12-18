% Paper 1, v2: gravity-only state of the FE model of one collapse case (CASE = case number of p1_case.m), built
% exactly as ts_fe_collapse builds it, to split the leg force at the collapse peak into its gravity part and the
% part carried for the wind. Writes out/gravNN.txt (and, for CASE = 1, the wind and self-weight the redundant members
% did not receive in the collapse runs).
here = fileparts(mfilename('fullpath'));  repo = fullfile(here, '..', '..');  od2 = fullfile(here, 'out');
addpath(fullfile(repo, 'TowerStudio3D'));  if exist('OCTAVE_VERSION','builtin'), addpath(fullfile(repo, 'octave_shims')); end
warning('off','all');
ic = str2double(getenv('CASE'));
r = {'slip','none'};  s = {'slip','both'};
C = containers.Map('KeyType','double','ValueType','any');
C(1) = {struct(r{:}), []};  C(5) = {struct(r{:},'imp',0), []};  C(6) = {struct(r{:},'imp',500), []};
C(7) = {struct(r{:},'bowdir','out'), []};  C(8) = {struct(r{:},'impshape','mode'), []};
C(9) = {struct(r{:},'ecc',false), []};  C(10) = {struct(r{:},'xbolt',false), []};  C(11) = {struct(r{:},'redundant',false), []};
C(13) = {struct(s{:}), []};  C(14) = {struct('slip','one'), []};  C(19) = {struct(s{:},'imp',0), []};
C(20) = {struct(s{:}), [8 0]};  C(21) = {struct(s{:}), [8 1]};  C(22) = {struct(s{:}), [8 3]};
C(23) = {struct(s{:}), [7 0.5]};  C(24) = {struct(s{:}), [7 1.0]};  C(25) = {struct(s{:},'redundant',false), []};
cc = C(ic);  o = cc{1};  bt = cc{2};
P = ts_default_spec();  if ~isempty(bt), P.bolt.table(:, bt(1)) = bt(2); end
m = ts_build(P);  L = ts_loads(m);  pg = L.pg;  pv = L.pw;
Sv = load(sprintf('%s/paper1/out/case%02d.mat', repo, ic));  Sv = Sv.S;
% the same model as ts_fe_collapse: perfect model -> buckling -> bows signed under pg + lam_cr pv (or the mode)
o0 = o;  o0.imp = 0;  fe0 = ts_fe_tower(m, o0);
B = ts_fe_buckle(fe0, ts_fe_map(fe0, m, pv), 3, ts_fe_map(fe0, m, pg));
hasImp = ~isfield(o,'imp') || o.imp > 0;
if hasImp && isfield(o,'impshape') && strcmp(o.impshape,'mode')
    o.phi = B.phi(:,1);  sg = [1 -1];  [~, k] = min(Sv.lam_all);  o.impsign = sg(k);
elseif hasImp
    o.pimp = pg + B.lam(1)*pv;
end
if hasImp, fe = ts_fe_tower(m, o); else, fe = fe0; end
G = ts_fe_static(fe, zeros(fe.ndof,1), ts_fe_map(fe, m, pg), struct('method','load','lam_max',1,'dlam0',0.5,'tol',1e-7,'store',false));
[~, ~, ~, out] = ts_fe_asm(fe, G.S);
Np = zeros(fe.nm,1);  for q = 1:fe.nm, Np(q) = mean(out.N(2, fe.mem(q).els)); end   % as the member table of ts_fe_gmnia
lg = find(Sv.grp == 1);  [~, k] = min(Sv.mem.N(lg));  k = lg(k);     % most compressed leg piece at the collapse peak
fid = fopen(sprintf('%s/grav%02d.txt', od2, ic), 'w');
fprintf(fid, '%d|piece %d|lam_u %.4f|N_peak %.2f kN|N_grav %.2f kN|(N_peak - N_grav)/lam_u %.2f kN|N_peak/lam_u %.2f kN|lam_cr check %.4f vs %.4f\n', ...
    ic, k, Sv.lam_u, Sv.mem.N(k)/1e3, Np(k)/1e3, (Sv.mem.N(k) - Np(k))/1e3/Sv.lam_u, Sv.mem.N(k)/1e3/Sv.lam_u, B.lam(1), Sv.lam_cr);
if ic == 1
    % loads the 120 redundant members did not receive: drag as ts_loads (Cd, V(z), normal component) and self-weight
    W = P.wind;  isr = fe.orig == 0;  pcs = find(isr);
    wv = [cos(W.dir*pi/180) sin(W.dir*pi/180) 0];  Fw = 0;  Wt = 0;
    for q = pcs(:).'
        nd = fe.mem(q).nodes;  xa = fe.X0(nd(1),:);  xb = fe.X0(nd(end),:);  ev = xb - xa;  Lq = norm(ev);  ev = ev/Lq;
        wp = wv - (ev*wv.')*ev;  V = W.Vref*(max(0.5*(xa(3)+xb(3)),2)/10)^W.expo;
        Fv = 0.5*W.rho_air*W.Cd*W.shield*fe.info.bw(q)*Lq*V^2*norm(wp)*wp;  Fw = Fw + Fv(1);
        Wt = Wt + P.mat.cf*P.mat.rho*fe.info.area(q)*Lq*9.81;
    end
    Fx = sum(L.pw(m.dofq == 1));
    fprintf(fid, 'redundants: %d pieces, wind they did not receive %.2f kN (%.1f %% of the %.2f kN applied), self-weight %.2f kN (with the connection factor %.2f)\n', numel(pcs), Fw/1e3, 100*Fw/Fx, Fx/1e3, Wt/1e3, P.mat.cf);
end
fclose(fid);
