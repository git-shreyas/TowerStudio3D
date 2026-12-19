1;
% Paper 1, v4 revision: force of every finite element as a linear function of the load factor and the
% connector forces, for the operator of export_op.m, and the code resistance of every member (ASCE 10-15 and
% IS 802, no resistance factor). With these the operator predicts the collapse factor from code column curves
% alone, without any input from the finite-element collapse analyses.
%   env: TOWER (1 study, 2 IS 802-sized), CLRS (hole clearance per connector, mm), MODES ('both one')
% Writes all_t{tower}_c{clr}_{mode}.mat with
%   E0 (ne x 1) element axial force per unit load factor, Eg (ne x 1) gravity force, EH (nc x ne) influence of
%   the connector forces (N_e = lam*E0 + Eg - EH.'*r, tension positive, r = q - kj*s as in opsolve.py),
%   orig (ne x 1) member of every element, Pc_asce / Pc_is (nb x 1) compression resistance, Pt (nb x 1)
%   tension resistance (net section, ASCE 10), sec names, grp, L0.
here = fileparts(mfilename('fullpath'));  repo = getenv('REPO');  if isempty(repo), repo = fullfile(here, '..', '..'); end
addpath(fullfile(repo,'TowerStudio3D')); addpath(fullfile(repo,'octave_shims')); warning('off','all');
so = struct('method','load','lam_max',1,'dlam0',1,'store',false); sc = 0.01; ep = 1e-7;
Z = load(fullfile(here, '..', 'v3', 'out', 'sized.mat'));
tw = str2num(getenv('TOWER')); clr = str2num(getenv('CLRS')); modes = strsplit(getenv('MODES'));
for im = 1:numel(modes)
  mode = modes{im};
  P = ts_default_spec(); if tw == 2, for fn = {'lev','pan','armsec','cap'}, P.(fn{1}) = Z.Ps.(fn{1}); end, end
  P.bolt.table(:,8) = clr; m = ts_build(P); L = ts_loads(m);
  fe = ts_fe_tower(m, struct('slip',mode,'imp',0)); c = fe.cn; nc = numel(c.J);
  p = ts_fe_map(fe, m, L.pw); pg = ts_fe_map(fe, m, L.pg);
  G = ts_fe_static(fe, zeros(fe.ndof,1), sc*p, so); [~, K, ~, oo] = ts_fe_asm(fe, G.S);
  B = sparse(fe.ndof, nc);
  for i = 1:nc, for q = 1:3
    dE = fe.dof(c.E(i),q); dJ = fe.dof(c.J(i),q);
    if dE > 0, B(dE,i) += c.a0(i,q); end
    if dJ > 0, B(dJ,i) -= c.a0(i,q); end
  end, end
  K = K + B*spdiags(c.kj(:) - oo.link.ck(:), 0, nc, nc)*B.';
  [~,~,~,o0] = ts_fe_asm(fe, G.S); N0 = o0.N(2,:);
  U = K \ [p, pg, B];                                      % displacement fields: wind, gravity, unit connector pairs
  free = find(fe.dof.' > 0); ne = numel(N0); D = zeros(ne, size(U,2));
  tic;
  for j = 1:size(U,2)
    sj = 1e-6/max(abs(U(:,j)));                             % perturbation of 1 micrometre, well above round-off
    S1 = G.S; u = zeros(size(fe.dof)); u(fe.dof > 0) = sj*U(fe.dof(fe.dof > 0), j);
    S1.U = S1.U + u(:,1:3);
    for nd = 1:size(u,1)
      w = u(nd,4:6);
      if any(w), W = [0 -w(3) w(2); w(3) 0 -w(1); -w(2) w(1) 0]; S1.R(:,:,nd) = expm(W)*S1.R(:,:,nd); end
    end
    [~,~,~,o1] = ts_fe_asm(fe, S1); D(:,j) = (o1.N(2,:) - N0).'/sj;
    if j == 3, printf('  %s: %.1f s per field, %d fields\n', mode, toc/3, size(U,2)); fflush(stdout); end
  end
  E0 = D(:,1); Eg = D(:,2); EH = D(:,3:end).';
  orig = zeros(ne,1); for k = 1:numel(fe.mem), orig(fe.mem(k).els) = fe.orig(k); end
  % code resistances of every member (the forces passed only select the active checks)
  nb = m.nb; Nd = -ones(nb,1);
  cA = ts_code_check('opt', struct('code','ASCE10')); cI = ts_code_check('opt', struct('code','IS802'));
  DA = ts_code_check('data', m, cA); SA = ts_code_check('sec', m);
  RA = ts_code_check('eval', DA, SA, ones(nb,1), Nd, m.P.mat, cA);
  RI = ts_code_check('eval', ts_code_check('data', m, cI), SA, ones(nb,1), Nd, m.P.mat, cI);
  Pc_asce = RA.Pc(:); Pt = RA.Pt(:); Pc_is = RI.Pc(:); KLr = RA.KLr(:);
  sec = m.secname; grp = m.grp(:); L0 = m.L0(:); Xi = m.Xi; Xj = m.Xj; face = m.face(:); pan = m.pan(:);
  fn = sprintf('all_t%d_c%d_%s.mat', tw, clr, mode);
  save('-v7', fn, 'E0', 'Eg', 'EH', 'orig', 'Pc_asce', 'Pc_is', 'Pt', 'KLr', 'grp', 'L0', 'Xi', 'Xj', 'sec', 'face', 'pan');
  printf('%s: %d elements, %d members, %d connectors\n', fn, ne, nb, nc);
end
