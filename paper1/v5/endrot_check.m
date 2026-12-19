% Linear check of the 'endrot' option: a very stiff bending spring reproduces rigid joints; released ends.
here = fileparts(mfilename('fullpath'));  repo = getenv('REPO');  if isempty(repo), repo = fullfile(here, '..', '..'); end
addpath(fullfile(repo,'TowerStudio3D')); if exist('OCTAVE_VERSION','builtin'), addpath(fullfile(repo,'octave_shims')); end;  warning('off','all');
P = ts_default_spec(); m = ts_build(P); L = ts_loads(m);
for v = {{'none','rigid'},{'none',1e8},{'none','pinned'},{'both','rigid'},{'both',1e8},{'both','pinned'}}
  o = struct('slip',v{1}{1},'endrot',v{1}{2},'nel',4,'imp',0);
  fe = ts_fe_tower(m, o);
  pg = ts_fe_map(fe, m, L.pg); pw = ts_fe_map(fe, m, L.pw);
  S = ts_fe_state(fe);
  [f, K] = ts_fe_asm(fe, S);
  u = K \ (pg + pw);
  [~,k] = max(fe.X0(1:fe.nj,3)); dx = u(fe.dof(k,1));
zz = fe.X0(1:fe.nj,3); kk = find(abs(zz - 24) < 1.5); dmid = mean(u(fe.dof(kk,1)));
fprintf('%s %s: top node z %.1f ux %.3f mm; mean ux of joints near 24 m %.3f mm\n', v{1}{1}, num2str(v{1}{2}), zz(k), 1e3*dx, 1e3*dmid);
end
