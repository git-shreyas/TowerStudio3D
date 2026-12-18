here = fileparts(mfilename('fullpath'));  cdir = getenv('CODEDIR');  if isempty(cdir), cdir = fullfile(here, '..', 'TowerStudio3D'); end
addpath(cdir);  if exist('OCTAVE_VERSION', 'builtin'), addpath(fullfile(here, '..', 'octave_shims')); end  % MATLAB-only functions for Octave
warning('off','all');
P = ts_default_spec();  m = ts_build(P);  L = ts_loads(m);
printf('== bar model: %d nodes, %d DOF (%d translations + %d rotations), %d bars (%d beam-column, groups %s), %d bolted\n', m.nn, m.ndof, nnz(m.dofq <= 3), nnz(m.dofq > 3), m.nb, m.nbeam, mat2str(unique(m.grp(m.isbeam)).'), nnz(m.isj));
% ---- stage 1 model (rigid joints)
tic; fe = ts_fe_tower(m, struct('imp',0,'slip','none')); tb = toc;
printf('== FE rigid: %d joints, %d pieces (%d redundants), %d X crossings, %d nodes, %d elements, %d DOF, %d fibres per angle, build %.2f s\n', size(fe.D.X,1), fe.nm, fe.info.nred, size(fe.info.cross,1), fe.nn, fe.ne, fe.ndof, size(fe.el.yf,1), tb);
tic; [fi,K] = ts_fe_asm(fe, ts_fe_state(fe)); ta = toc; printf('one assembly (internal force + tangent): %.2f s\n', ta);
pg = ts_fe_map(fe, m, L.pg);  pw = ts_fe_map(fe, m, L.pw);
u = K\pw;  printf('linear top displacement (node %d, z %.1f) under the wind: FE %.2f mm\n', m.topnode, m.X(m.topnode,3), 1e3*u(fe.dof(m.topnode,1)));
G = ts_fe_static(fe, zeros(fe.ndof,1), pg, struct('method','load','lam_max',1,'dlam0',0.5,'store',false));
[~,KG] = ts_fe_asm(fe, G.S);  Mo = ts_fe_modal(fe, KG, 6);
printf('FE frequencies at the gravity state: %s Hz\n', num2str(Mo.f.', ' %.3f'));
Gb = ts_static(m, zeros(m.ndof,1), L.pg, struct('mode','load','targets',1,'ds0',0.25,'dsmax',0.5));
[~,Kb] = ts_assemble(Gb.U(:,end), m, Gb.st);  Mb = ts_modal(m, Kb, 6);
printf('bar model frequencies at the gravity state: %s Hz\n', num2str(Mb.f(:).', ' %.3f'));
ub = Kb \ L.pw;  printf('bar model linear top displacement under the wind (gravity-state tangent): %.2f mm\n', 1e3*ub(m.dofmap(m.topnode,1)));
printf('apex: FE linear ux %.2f mm, bar %.2f mm\n', 1e3*u(fe.dof(m.apex,1)), 1e3*ub(m.dofmap(m.apex,1)));
% ---- stage 2: connectors
fe0 = fe;  tic; fe = ts_fe_tower(m, struct('imp',0)); printf('== FE with slip: %d connectors, %d DOF, built in %.2f s\n', numel(fe.cn.J), fe.ndof, toc);
pg = ts_fe_map(fe, m, L.pg);  pw = ts_fe_map(fe, m, L.pw);
[~,K0] = ts_fe_asm(fe, ts_fe_state(fe));  [~,K00] = ts_fe_asm(fe0, ts_fe_state(fe0));
u = K0\pw;  u0 = K00\ts_fe_map(fe0, m, L.pw);
printf('linear top ux under wind: slip (stick) %.2f mm, rigid %.2f mm\n', 1e3*u(fe.dof(m.topnode,1)), 1e3*u0(fe0.dof(m.topnode,1)));
Mo = ts_fe_modal(fe, K0, 4);  Mo0 = ts_fe_modal(fe0, K00, 4);
printf('f no gravity (slip, stick) %s Hz; rigid %s Hz\n', num2str(Mo.f.',' %.3f'), num2str(Mo0.f.',' %.3f'));
G = ts_fe_static(fe, pg, pw, struct('method','load','lam_max',3,'dlam0',0.5,'store',false));
S = G.S;  ns = nnz(abs(S.st.cz) > 0.9);
printf('3 x wind: ok %d, lam %.2f, %d of %d connector ends slipping (|z| > 0.9), max slip %.2f mm\n', G.ok, G.lam(end), ns, numel(S.st.cz), 1e3*max(abs(S.st.cd)));
% ---- member and bolt checks
tic; [C, fe2] = ts_fe_design(m, L.pg, L.pw); t = toc;
printf('== FE design check (LC2, bows L/250, slip): ok %d lam %.3f, %.1f s\n', C.ok, C.lam, t);  disp(C.max);
Gs = ts_static(m, L.pg, L.pw, struct('mode','load','targets',1));  Nb = Gs.N(:,end);
Tb = ts_checks(m, Nb, Nb, abs(Gs.DJ(:,end)));
printf('bar model: max compression util %.3f, tension %.3f, bolt %.3f\n', max(Tb.Util_compression), max(Tb.Util_tension), max(Tb.Util_bolt));
g = C.gov;  for i = 1:12, printf('%4d %-10s %-9s cl%d Nmin %8.2f  sec %.3f  asce %.3f  bolt %.3f  slip %.3f  gov %.3f\n', g.Member(i), g.Group{i}, g.Section{i}, g.Class(i), g.Nmin_kN(i), g.Util_section_FE(i), g.Util_compression_ASCE10(i), g.Util_bolt(i), g.Slip_mm(i), g.Util_governing(i)); end
[~, ic] = max(g.Util_compression_ASCE10);  [~, ib2] = max(g.Util_bolt);  [~, it2] = max(ts_getf(g,'Util_tension',zeros(size(g.Member))));
printf('max compression: member %d FE %.3f, bar %.3f\n', g.Member(ic), g.Util_compression_ASCE10(ic), Tb.Util_compression(g.Member(ic)));
printf('max bolt: member %d FE %.3f, bar %.3f\n', g.Member(ib2), g.Util_bolt(ib2), Tb.Util_bolt(g.Member(ib2)));
printf('class 4 pieces: %d of %d; min Aeff/A %.3f; connectors past slip %d of %d, max slip %.2f mm\n', nnz(C.pieces.class == 4), numel(C.pieces.class), min(C.pieces.Aeff_A), nnz(C.bolts.Slip_ratio > 1), numel(C.bolts.Slip_ratio), C.max.slip_mm);
pk = find(m.pan > m.np);  ip = find(ismember(g.Member, pk));
printf('worst peak member: %d %s %s gov %.3f\n', g.Member(ip(1)), g.Group{ip(1)}, g.Section{ip(1)}, g.Util_governing(ip(1)));

% ---- model description: groups, sections, masses, loads
gname = {'leg','horizontal','diagonal','plan','arm'};
for g = 1:max(m.grp)
  e = find(m.grp == g);  if isempty(e), continue; end
  u = unique(m.secname(e));
  printf('group %d %-10s: %3d members, %d bolted, sections %s, mass %.0f kg\n', g, gname{min(g,5)}, numel(e), nnz(m.isj(e)), strjoin(u(:).', ' '), sum(m.L0(e).*m.area(e))*P.mat.rho);
end
printf('steel mass with connection factor %.1f kg (bare %.1f kg), hardware %.0f kg\n', m.steel_mass, sum(m.L0(:).*m.area(:))*P.mat.rho, m.hwmass);
X = m.X(m.dofnode,:);  q = m.dofq(:);
for nmv = {'pg','pw','pb'}
  p = L.(nmv{1});  printf('load %s: Fx %.2f Fy %.2f Fz %.2f kN, Mx-base %.1f kN m\n', nmv{1}, sum(p(q==1))/1e3, sum(p(q==2))/1e3, sum(p(q==3))/1e3, sum(p(q==1).*X(q==1,3))/1e3);
end
for r = 2:3
  B = ts_bolt_props(P.bolt.table(r,:), P.bolt);
  printf('bolt group %d: preload %.2f kN, slip load %.2f kN, shear %.2f kN, bearing %.2f kN, gap %.2f mm, kj %.3g N/m\n', r, B.preload/1e3, B.Fy/1e3, B.Fv/1e3, B.Fb/1e3, 1e3*B.gap, B.kj);
end
% ---- joint law on a growing cyclic slip path (diagonal group), for the figure
e = find(m.isj & m.grp == 3, 1);
qq = struct('kj',m.kj(e),'Fy',m.Fy(e),'gap',m.gap(e),'kbr',m.kbr(e),'alpha',m.alpha,'nbw',m.nbw,'eps_s',m.eps_s,'sub',m.sub);
tt = linspace(0,1,801);  dpath = 3e-3*sin(4*pi*tt).*tt;  Nj = zeros(size(tt));  d0 = 0;  z0 = 0;
for k = 2:numel(tt), [Nj(k), ~, z0] = ts_fe_slip(dpath(k), d0, z0, qq);  d0 = dpath(k); end
JL = struct('d', dpath, 'N', Nj, 'q', qq);
% ---- FE engine verification
T = ts_fe_selftest(true);
save('-v7', 'out_extra/extra.mat', 'JL', 'T', 'C');
