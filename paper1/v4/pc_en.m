1;
% Compression resistance of every member to EN 50341-1 / EN 1993-3-1 Annex G for both towers (Table 9 of the paper).
here = fileparts(mfilename("fullpath")); repo = getenv("REPO"); if isempty(repo), repo = fullfile(here, "..", ".."); end
addpath(fullfile(repo,'TowerStudio3D')); addpath(fullfile(repo,'octave_shims')); warning('off','all');
Z = load(fullfile(repo,'paper1','v3','out','sized.mat'));
for tw = [1 2]
  P = ts_default_spec(); if tw == 2, for fn = {'lev','pan','armsec','cap'}, P.(fn{1}) = Z.Ps.(fn{1}); end, end
  P.bolt.table(:,8) = 2; m = ts_build(P); nb = m.nb;
  c = ts_code_check('opt', struct('code','EN50341'));
  R = ts_code_check('eval', ts_code_check('data', m, c), ts_code_check('sec', m), ones(nb,1), -ones(nb,1), m.P.mat, c);
  Pc_en = R.Pc(:); save('-v7', sprintf('pc_en_t%d.mat', tw), 'Pc_en');
  printf('tower %d: fy %.0f MPa; bar 14 %s Pc_en %.1f kN; bar 48 %.1f; bar 106 %.1f; squash bar 14 %.1f kN\n', tw, m.P.mat.fy/1e6, m.secname{14}, Pc_en(14)/1e3, Pc_en(48)/1e3, Pc_en(106)/1e3, m.area(14)*m.P.mat.fy/1e3);
end
