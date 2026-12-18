% Paper 1, v3: the collapse mechanism of every FE case, from the saved states at the peak (Upeak) and at the end of
% the static path after the 3 % drop (Uend): growth of the bow of every member piece between the two states.
% Writes out/postpeak.txt.
1;
function b = bowof(P)
  a = P(1,:); e = P(end,:); t = (e-a)/norm(e-a); d = P - a; d = d - (d*t')*t; b = max(sqrt(sum(d.^2,2)));
end
here = fileparts(mfilename('fullpath'));  repo = getenv('REPO');  if isempty(repo), repo = fullfile(here, '..', '..'); end
od = fullfile(repo, 'paper1', 'out');  fid = fopen(fullfile(here, 'out', 'postpeak.txt'), 'w');
for c = [1:15 17:25 27:29]
  S = getfield(load(sprintf('%s/case%02d.mat', od, c)), 'S');
  P1 = S.X0 + S.Upeak;  P2 = S.X0 + S.Uend;  nm = numel(S.memnodes);  db = zeros(nm,1);
  for m = 1:nm, id = S.memnodes{m}; if numel(id) >= 3, db(m) = bowof(P2(id,:)) - bowof(P1(id,:)); end, end
  [v, o] = sort(db, 'descend');  k = o(1);  z = S.X0(S.memnodes{k}([1 end]), 3);
  fprintf(fid, 'case %2d lam_u %.3f lam_end %.3f: largest bow growth %s (grp %d) z %.2f-%.2f m: %.2f mm; next %s %.2f mm, %s %.2f mm\n', ...
     c, S.lam_u, S.lam(end), S.secname{k}, S.grp(k), min(z), max(z), 1e3*v(1), S.secname{o(2)}, 1e3*v(2), S.secname{o(3)}, 1e3*v(3));
end
fclose(fid);  type(fullfile(here, 'out', 'postpeak.txt'));
