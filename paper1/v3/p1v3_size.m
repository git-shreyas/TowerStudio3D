% Paper 1, v3: IS 802 sizing of the study tower geometry (same design set as p1v2_is802.m); saves the sized
% project to out/sized.mat and prints which project fields changed.
here = fileparts(mfilename('fullpath'));  repo = getenv('REPO');  if isempty(repo), repo = fullfile(here, '..', '..'); end  %
addpath(fullfile(repo, 'TowerStudio3D'));  if exist('OCTAVE_VERSION','builtin'), addpath(fullfile(repo, 'octave_shims')); end
warning('off','all');
P = ts_default_spec();  P.arms(:,7) = 0;  P.cap.mass = 0;
Vd = ts_is802('Vd', 39, 2, 2);
cl = struct('V', Vd, 'Vi', 0, 't', 0, 'Gt', 1, 'Gc', 1, 'terrain', 2, 'Vb', 39, 'level', 2, 'sf', 1.02, 'nsub', 1, 'tip', 3500);
L = ts_loadset('IS802', P, cl);  L.comb = L.comb([L.comb.use]);  P.loads = L;
co = struct('code','IS802','lim',[150 150 250]);
[Ps, H] = ts_autosize(P, co);
f = fieldnames(P);
for i = 1:numel(f), if ~isequal(P.(f{i}), Ps.(f{i})), fprintf('changed field: %s\n', f{i}); end, end
g = H.groups;  for i = 1:size(g,1), fprintf('%s: %s -> %s, u %.3f, %s\n', g{i,1}, g{i,2}, g{i,3}, g{i,4}, g{i,5}); end
C = H.C;  fprintf('bolts umax %.3f; mass %.1f kg\n', max(C.R.ub(:)), sum(ts_build(Ps).L0(:).*ts_build(Ps).area(:))*Ps.mat.rho);
save('-v7', fullfile(here, 'out', 'sized.mat'), 'Ps', 'H');
