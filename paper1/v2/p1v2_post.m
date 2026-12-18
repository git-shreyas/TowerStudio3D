% Paper 1, v2: numbers taken from the saved collapse runs (paper1/out/caseNN.mat); no new analysis.
% Writes out/p1v2_post.txt and out/p1v2_post.mat.
here = fileparts(mfilename('fullpath'));  repo = fullfile(here, '..', '..');  od2 = fullfile(here, 'out');
addpath(fullfile(repo, 'TowerStudio3D'));  if exist('OCTAVE_VERSION','builtin'), addpath(fullfile(repo, 'octave_shims')); end
warning('off','all');
od = fullfile(repo, 'paper1', 'out');
ld = @(c) getfield(load(sprintf('%s/case%02d.mat', od, c)), 'S');
m = ts_build(ts_default_spec());
fid = fopen(fullfile(od2, 'p1v2_post.txt'), 'w');  pr = @(varargin) fprintf(fid, varargin{:});
d = m.Xj - m.Xi;  Lb = sqrt(sum(d.^2,2));  xm = 0.5*(m.Xi(:,1) + m.Xj(:,1));
nface = abs(d(:,2)) > abs(d(:,1));           % lies in a face normal to x (the wind direction)
% ---- A. X-bracing forces by face, per unit lambda (mean over the members of the face; member = mean of its pieces)
P = struct();
cases = [1 20 14 21 13 22 23 24 19 5 11 25 12 15];
pr('A. Diagonal forces by face at the collapse peak, kN per unit lambda (mean of the X diagonals of the face)\n');
pr('case  lam_u  | panel: leeward-face  windward-face  parallel-faces(|N|) ...\n');
for c = cases
    S = ld(c);  ok = S.orig > 0;
    Nb = accumarray(S.orig(ok), S.mem.N(ok), [m.nb 1], @mean)/1e3/S.lam_u;
    pr('%2d  %.3f |', c, S.lam_u);
    for pn = 1:8
        sel = find(m.grp == 3 & m.pan == pn);
        lee = sel(nface(sel) & xm(sel) > 0);  wnd = sel(nface(sel) & xm(sel) < 0);  par = sel(~nface(sel));
        v = [mean(Nb(lee)) mean(Nb(wnd)) mean(abs(Nb(par)))];
        P.face(c, pn, :) = v;
        pr(' p%d %+6.1f %+6.1f %5.1f |', pn, v);
    end
    pr('\n');
end
% angle of the panel-1 diagonals to the horizontal
sel = find(m.grp == 3 & m.pan == 1 & nface);  th = asind(abs(d(sel,3))./Lb(sel));
pr('panel-1 face diagonals: length %.3f m, angle to the horizontal %.2f deg\n', mean(Lb(sel)), mean(th));
P.th1 = mean(th);
% ---- B. most compressed leg piece at the peak, its force, and the vertical component lost by the leeward-face diagonals
pr('\nB. Leeward base leg vs leeward-face panel-1 diagonal\n');
for c = [1 20 14 21 13 22]
    S = ld(c);  lg = find(S.grp == 1);  [Nl, k] = min(S.mem.N(lg));  k = lg(k);
    pr('case %2d: leg piece %d (%s, L %.3f m) N/lam %.1f kN; leeward diag N/lam %.1f, vertical comp %.1f\n', c, k, S.secname{k}, S.Lmem(k), Nl/1e3/S.lam_u, P.face(c,1,1), P.face(c,1,1)*sind(P.th1));
end
% ---- C. bolt-group forces at the peak (bolted bar members: horizontals and diagonals; max |N| over their pieces)
Rv = 75.36;  Rb = 150.5;  Rnom = Rv*1.25;
pr('\nC. Bolt-group forces at the collapse peak (2 x M16 6.8: design shear %.1f kN, unfactored %.1f, bearing %.1f)\n', Rv, Rnom, Rb);
bolted = find(m.isj(:) & ismember(m.grp(:), [2 3]));
for c = [1 20 14 21 13 22 23 24 12 15 11 25]
    S = ld(c);  ok = S.orig > 0;
    Nmx = accumarray(S.orig(ok), abs(S.mem.N(ok)), [m.nb 1], @max)/1e3;
    nb = Nmx(bolted);  [mx, k] = max(nb);  b = bolted(k);
    s = sprintf('case %2d lam_u %.3f: max %.1f kN (%.1f per lam) in bar %d (%s, grp %d, panel %d); members > %.1f: %d, > %.1f: %d, > %.1f: %d of %d', ...
        c, S.lam_u, mx, mx/S.lam_u, b, m.secname{b}, m.grp(b), m.pan(b), Rv, sum(nb > Rv), Rnom, sum(nb > Rnom), Rb, sum(nb > Rb), numel(nb));
    if isfield(S, 'cn_N'), s = sprintf('%s; connectors: max |N| %.1f kN, ends > %.1f: %d of %d', s, max(abs(S.cn_N))/1e3, Rv, sum(abs(S.cn_N)/1e3 > Rv), numel(S.cn_N)); end
    pr('%s\n', s);
    P.bolt(c,:) = [S.lam_u mx sum(nb > Rv) sum(nb > Rnom) sum(nb > Rb) numel(nb)];
end
% ---- D. connector statistics of case 13
S = ld(13);  ad = abs(S.cn_slip)*1e3;  gm = ismember(m.grp(S.cn_mem), 3);
pr('\nD. case 13 connectors: %d ends; |N| >= 0.95 Fs: %d; slip >= 1.00 mm: %d; >= 0.95 mm: %d; >= 0.90 mm: %d; max %.2f mm\n', numel(ad), ...
    sum(abs(S.cn_N) >= 0.95*S.cn_Fy), sum(ad >= 1.0), sum(ad >= 0.95), sum(ad >= 0.9), max(ad));
pr('   diagonals: median %.2f mm, > 0.5 mm %d of %d; horizontals: median %.2f, > 0.5 mm %d of %d\n', median(ad(gm)), sum(ad(gm) > 0.5), sum(gm), median(ad(~gm)), sum(ad(~gm) > 0.5), sum(~gm));
% ---- E. the most deformed member of case 1 and its other half
S = ld(1);  pc = find(S.orig == S.orig(S.fail(1)));
for k = pc(:).', pr('E. case 1 piece %d (bar %d %s): N %.1f kN (N/Npl %.3f), ep %.4f, bow %.1f mm\n', k, S.orig(k), S.secname{k}, S.mem.N(k)/1e3, S.mem.N(k)/(S.area(k)*355e6), S.mem.epmax(k), 1e3*S.mem.bow(k)); end
% ---- F. bar model: first member at its capacity (event lambda: last step before and the step at which it was found)
pr('\nF. Bar model events (compression cap): the step before and the step at which the cap was found\n');
for c = [26 16]
    S = ld(c);  e = S.events;  t3 = find([e.type] == 3);
    for i = t3, lb = max([0, S.lam(S.lam < e(i).lam - 1e-9)]);  pr('case %d: bar %3d (%s, grp %d) between lam %.3f and %.3f (event)\n', c, e(i).bar, m.secname{e(i).bar}, m.grp(e(i).bar), lb, e(i).lam); end
    P.ev{c} = e;
end
% ---- G. which end is "the first end" of the bolted members
lo = m.Xi(bolted,3) < m.Xj(bolted,3) - 1e-9;  eq = abs(m.Xi(bolted,3) - m.Xj(bolted,3)) < 1e-9;
pr('\nG. bolted members: first end lower %d, higher %d, level (horizontals) %d\n', sum(lo), sum(~lo & ~eq), sum(eq));
% ---- H. elastic buckling factor against the collapse factor
pr('\nH. lam_cr/lam_u - 1 over the FE cases:\n');
r = [];  for c = [1:15 17:25 27:29], S = ld(c);  r(end+1,:) = [c, S.lam_cr/S.lam_u - 1]; end
[~, i1] = min(r(:,2));  [~, i2] = max(r(:,2));
pr('min %.1f %% (case %d), max %+.1f %% (case %d)\n', 100*r(i1,2), r(i1,1), 100*r(i2,2), r(i2,1));
% ---- I. same-mesh slip effect
pr('\nI. slip at both ends vs rigid, same mesh: 4 el %.1f %%, 6 el %.1f %%, 8 el %.1f %%\n', 100*(ld(17).lam_u/ld(2).lam_u-1), 100*(ld(13).lam_u/ld(1).lam_u-1), 100*(ld(18).lam_u/ld(3).lam_u-1));
fclose(fid);  save('-v7', fullfile(od2, 'p1v2_post.mat'), 'P');
type(fullfile(od2, 'p1v2_post.txt'));
