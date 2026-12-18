1;
here = fileparts(mfilename('fullpath'));  repo = getenv('REPO');  if isempty(repo), repo = fullfile(here, '..', '..'); end
addpath(fullfile(repo,'TowerStudio3D')); addpath(fullfile(repo,'octave_shims')); warning('off','all');
so = struct('method','load','lam_max',1,'dlam0',1,'store',false); sc = 0.01;
Z = load(fullfile(here, '..', 'v3', 'out', 'sized.mat'));
bars = str2num(getenv('BARS')); tw = str2num(getenv('TOWER')); clr = str2num(getenv('CLRS'));
for mode = {'both','one'}
  P = ts_default_spec(); if tw == 2, for fn = {'lev','pan','armsec','cap'}, P.(fn{1}) = Z.Ps.(fn{1}); end, end
  P.bolt.table(:,8) = clr; m = ts_build(P); L = ts_loads(m);
  fe = ts_fe_tower(m, struct('slip',mode{1},'imp',0)); c = fe.cn; nc = numel(c.J);
  p = ts_fe_map(fe, m, L.pw); pg = ts_fe_map(fe, m, L.pg);
  G = ts_fe_static(fe, zeros(fe.ndof,1), sc*p, so); [~, K, ~, oo] = ts_fe_asm(fe, G.S);
  B = sparse(fe.ndof, nc);
  for i = 1:nc, for q = 1:3
    dE = fe.dof(c.E(i),q); dJ = fe.dof(c.J(i),q);
    if dE > 0, B(dE,i) += c.a0(i,q); end
    if dJ > 0, B(dJ,i) -= c.a0(i,q); end
  end, end
  K = K + B*spdiags(c.kj(:) - oo.link.ck(:), 0, nc, nc)*B.';
  [~,~,~,o0] = ts_fe_asm(fe, G.S); Nw = o0.N(2,:).'/sc; ep = 1e-7;
  ELL = zeros(fe.ndof, numel(bars)); asmN = zeros(numel(bars),1);
  for ib = 1:numel(bars)
    pcs = find(fe.orig(:) == bars(ib)); best = Inf; e = 0; kp = 0;
    for k = pcs.', for ee = fe.mem(k).els(:).', if abs(Nw(ee)) > abs(best) || best == Inf, best = Nw(ee); e = ee; kp = k; end, end, end
    % use the middle element of the most loaded piece
    els = fe.mem(kp).els(:); j = ceil(numel(els)/2); e = els(j); n1 = fe.mem(kp).nodes(j); n2 = fe.mem(kp).nodes(j+1);
    N0 = o0.N(2,e); asmN(ib) = Nw(e);
    for nd = [n1 n2], for q = 1:3
      S1 = G.S; S1.U(nd,q) += ep; [~,~,~,o1] = ts_fe_asm(fe, S1);
      if fe.dof(nd,q) > 0, ELL(fe.dof(nd,q),ib) = (o1.N(2,e) - N0)/ep; end
      if fe.dof(nd,3+q) > 0
        w = zeros(3,1); w(q) = ep; W = [0 -w(3) w(2); w(3) 0 -w(1); -w(2) w(1) 0];
        S1 = G.S; S1.R(:,:,nd) = expm(W)*S1.R(:,:,nd); [~,~,~,o1] = ts_fe_asm(fe, S1);
        ELL(fe.dof(nd,3+q),ib) = (o1.N(2,e) - N0)/ep;
      end
    end, end
  end
  KE = K \ [p, pg, ELL];
  HB = B.'*KE(:,3:end); NB0 = (ELL.'*KE(:,1)); NBg = (ELL.'*KE(:,2));
  fn = sprintf('bars_t%d_c%d_%s.mat', tw, clr, mode{1});
  save('-v7', fn, 'HB', 'NB0', 'NBg', 'bars', 'asmN');
  printf('%s: bars %s | n0 functional %s | asm %s kN\n', fn, mat2str(bars), mat2str(round(NB0.'/100)/10), mat2str(round(asmN.'/100)/10));
end
