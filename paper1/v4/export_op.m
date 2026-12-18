1;
here = fileparts(mfilename('fullpath'));  repo = getenv('REPO');  if isempty(repo), repo = fullfile(here, '..', '..'); end
addpath(fullfile(repo,'TowerStudio3D')); addpath(fullfile(repo,'octave_shims')); warning('off','all');
so = struct('method','load','lam_max',1,'dlam0',1,'store',false); sc = 0.01;
tw = str2num(getenv('TOWER')); if isempty(tw), tw = 1; end
Z = load(fullfile(here, '..', 'v3', 'out', 'sized.mat'));
CL = str2num(getenv('CLRS')); if isempty(CL), CL = 0:6; end
ET = str2num(getenv('ETA'));
for clr = CL
  P = ts_default_spec(); if tw == 2, for fn = {'lev','pan','armsec','cap'}, P.(fn{1}) = Z.Ps.(fn{1}); end, end
  P.bolt.table(:,8) = clr; if ~isempty(ET), P.bolt.table(:,7) = ET; end;  m = ts_build(P); L = ts_loads(m);
  MD = getenv('MODES'); if isempty(MD), MD = 'both one'; end
  for mode = strsplit(MD, ' ')
    fe = ts_fe_tower(m, struct('slip',mode{1},'imp',0)); c = fe.cn; nc = numel(c.J);
    p = ts_fe_map(fe, m, L.pw); pg = ts_fe_map(fe, m, L.pg);
    G = ts_fe_static(fe, zeros(fe.ndof,1), sc*p, so);
    [~, K, ~, oo] = ts_fe_asm(fe, G.S);
    B = sparse(fe.ndof, nc);
    for i = 1:nc, for q = 1:3
      dE = fe.dof(c.E(i),q); dJ = fe.dof(c.J(i),q);
      if dE > 0, B(dE,i) += c.a0(i,q); end
      if dJ > 0, B(dJ,i) -= c.a0(i,q); end
    end, end
    K = K + B*spdiags(c.kj(:) - oo.link.ck(:), 0, nc, nc)*B.';
    [~,~,~,ow] = ts_fe_asm(fe, G.S); Nw = ow.N(2,:).'/sc;
    ok = fe.orig(:) > 0; lgp = find(ok & ismember(fe.orig(:), find(m.grp==1)));
    % most compressed leg element
    Ne = Nw; best = Inf; eleg = 0; kp = 0;
    for k = lgp.', for e = fe.mem(k).els(:).', if Ne(e) < best, best = Ne(e); eleg = e; kp = k; end, end, end
    j = find(fe.mem(kp).els == eleg); n1 = fe.mem(kp).nodes(j); n2 = fe.mem(kp).nodes(j+1);
    % leg force functional by finite differences on the translations of its two nodes
    ell = zeros(fe.ndof,1); [~,~,~,o0] = ts_fe_asm(fe, G.S); N0 = o0.N(2,eleg); ep = 1e-7;
    for nd = [n1 n2], for q = 1:3
      S1 = G.S; S1.U(nd,q) += ep; [~,~,~,o1] = ts_fe_asm(fe, S1);
      if fe.dof(nd,q) > 0, ell(fe.dof(nd,q)) = (o1.N(2,eleg) - N0)/ep; end
    end, end
    for nd = [n1 n2], for q = 1:3
      if size(fe.dof,2) < 3+q || fe.dof(nd,3+q) <= 0, continue; end
      w = zeros(3,1); w(q) = ep; W = [0 -w(3) w(2); w(3) 0 -w(1); -w(2) w(1) 0];
      S1 = G.S; S1.R(:,:,nd) = expm(W)*S1.R(:,:,nd); [~,~,~,o1] = ts_fe_asm(fe, S1);
      ell(fe.dof(nd,3+q)) = (o1.N(2,eleg) - N0)/ep;
    end, end
    KB = K \ [p, pg, full(B), ell];
    s0 = B.'*KB(:,1); sg = B.'*KB(:,2); C = B.'*KB(:,3:2+nc); h = B.'*KB(:,end);
    n0 = ell.'*KB(:,1); ng = ell.'*KB(:,2);
    cm = fe.info.cnmem(:); 
    fn = sprintf('op_t%d_c%d_%s%s.mat', tw, clr, mode{1}, getenv('TAG'));
    kj = c.kj(:); Fy = c.Fy(:); gap = c.gap(:); kbr = c.kbr(:); alpha = c.alpha; nbw = c.nbw; eps_s = c.eps_s;
    grp = m.grp(:); pan = m.pan(:); Xi = m.Xi; Xj = m.Xj; legbar = fe.orig(kp); XJ = fe.X0(c.J,:); Nleg_asm = -Nw(eleg);
    save('-v7', fn, 'C','s0','sg','h','n0','ng','kj','Fy','gap','kbr','alpha','nbw','eps_s','cm','grp','pan','Xi','Xj','legbar','Nleg_asm','XJ');
    printf('%s: nc %d, n0 (functional) %.2f kN vs asm %.2f kN; ng %.2f kN\n', fn, nc, -n0/1e3, Nleg_asm/1e3, -ng/1e3);
  end
end
if exist('zbw.mat', 'file'), return; end
% universal Bouc-Wen backbone z(x), x = d/dy
q1 = struct('kj',1,'Fy',1,'gap',1e9,'kbr',0,'alpha',0,'nbw',m.nbw,'eps_s',m.eps_s,'sub',m.sub);
x = [0:0.01:5, 5.1:0.1:50, 51:1:3000].'; z = zeros(size(x));
for i = 1:numel(x), z(i) = ts_fe_slip(x(i), 0, 0, q1); end
save('-v7', 'zbw.mat', 'x', 'z');
