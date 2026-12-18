% Paper 1, v2: the bar-model push-overs (cases 26 rigid, 16 bolt slip) with steps ten times finer than in p1_case.m
% (displacement step 2 mm at the body corner instead of up to 20 mm), to fix the load factor at which each member
% reaches its code capacity. Writes out/barfine.txt and out/barfineNN.mat.
here = fileparts(mfilename('fullpath'));  repo = fullfile(here, '..', '..');  od2 = fullfile(here, 'out');
addpath(fullfile(repo, 'TowerStudio3D'));  if exist('OCTAVE_VERSION','builtin'), addpath(fullfile(repo, 'octave_shims')); end
warning('off','all');
fid = fopen(fullfile(od2, 'barfine.txt'), 'w');
for ic = [26 16]
    P = ts_default_spec();  if ic == 26, P.bolt.table(:,1) = 0; end
    m = ts_build(P);  L = ts_loads(m);
    G = ts_static(m, zeros(m.ndof,1), L.pg, struct('mode','load','targets',1,'ds0',0.25,'dsmax',0.5));
    cdof = m.dofmap(m.topnode,1);  u0 = G.U(cdof,end);
    B = ts_static(m, L.pg, L.pw, struct('mode','disp','targets',u0+0.6,'cdof',cdof,'u0',G.U(:,end),'st0',G.st,'ds0',0.002,'dsmax',0.002,'maxsteps',2000));
    [~, ap] = max(m.X(:,3));  adof = m.dofmap(ap,1);
    [lm, k] = max(B.lam);
    fprintf(fid, 'case %d: %d steps, max lam %.4f at step %d, apex %.0f mm; %s\n', ic, numel(B.lam), lm, k, 1e3*(B.U(adof,k) - G.U(adof,end)), B.msg);
    e = B.events;
    for i = find([e.type] == 3)
        lb = max([0, B.lam(B.lam < e(i).lam - 1e-12)]);
        fprintf(fid, '   cap: bar %3d (%s, grp %d) between lam %.4f and %.4f\n', e(i).bar, m.secname{e(i).bar}, m.grp(e(i).bar), lb, e(i).lam);
    end
    S = struct('lam', B.lam, 'ucorner', B.ctrl - u0, 'uapex', B.U(adof,:) - G.U(adof,end), 'events', e);
    save('-v7', sprintf('%s/barfine%02d.mat', od2, ic), 'S');
end
fclose(fid);  type(fullfile(od2, 'barfine.txt'));
