% Post-processing of cases 51-56 for Section 5.10: study tower at equal top deflection, forces and plastic
% strain in the side-face X bracing at 21-24 m (bars 105, 106, 109, 110), sized tower path after the peak.
here = fileparts(mfilename('fullpath'));  o = fullfile(here, 'out');
A = load(fullfile(o,'case51.mat')); A = A.S;  B = load(fullfile(o,'case52.mat')); B = B.S;
for uu = [0.1 0.2 0.3]
  la = interp1(A.u, A.lam, uu);  lb = interp1(B.u, B.lam, uu);
  fprintf('study tower, top deflection %.0f mm: rigid %.3f, slip %.3f, loss %.1f%%\n', 1e3*uu, la, lb, 100*(1-lb/la));
end
fprintf('study tower, last step: rigid %.3f at %.0f mm, slip %.3f at %.0f mm, loss %.1f%%\n', A.lam(end), 1e3*A.u(end), B.lam(end), 1e3*B.u(end), 100*(1-B.lam(end)/A.lam(end)));
for c = [51 52]
  S = load(fullfile(o, sprintf('case%d.mat', c))); S = S.S;
  for p = find(ismember(S.orig(:)', [105 106 109 110]))
    nd = S.memnodes{p};  e = find(ismember(S.n1, nd) & ismember(S.n2, nd));  [~, j] = max(abs(S.Nel(e)));
    fprintf('case %d piece %d bar %d %s: N %.1f kN, max plastic strain %.4f\n', c, p, S.orig(p), S.secname{p}, S.Nel(e(j))/1e3, max(S.epel(e)));
  end
end
for c = [54 55]
  S = load(fullfile(o, sprintf('case%d.mat', c))); S = S.S;
  fprintf('case %d: peak %.4f at step %d of %d, last %.4f\n', c, max(S.lam), S.k_peak, numel(S.lam), S.lam(end));
end
