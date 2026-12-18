% Paper 1, v2: how strong the study tower is for a code wind load. IS 802 (Part 1/Sec 1) design loads of the
% Paper 2 set (wind zone 2, Vb = 39 m/s, reliability level 2, terrain category 2, strength factor 1.02), applied to
% the study tower as it is (strength utilisation of its members), and the IS 802 sizing of the same geometry.
% Prints to the screen; run_v2.sh keeps the output in out/is802.txt.
here = fileparts(mfilename('fullpath'));  repo = fullfile(here, '..', '..');
addpath(fullfile(repo, 'TowerStudio3D'));  if exist('OCTAVE_VERSION','builtin'), addpath(fullfile(repo, 'octave_shims')); end
warning('off','all');
P = ts_default_spec();  P.arms(:,7) = 0;  P.cap.mass = 0;      % wire and hardware weights come from the IS 802 cases
Vd = ts_is802('Vd', 39, 2, 2);
cl = struct('V', Vd, 'Vi', 0, 't', 0, 'Gt', 1, 'Gc', 1, 'terrain', 2, 'Vb', 39, 'level', 2, 'sf', 1.02, 'nsub', 1, 'tip', 3500);
L = ts_loadset('IS802', P, cl);  L.comb = L.comb([L.comb.use]);  P.loads = L;
co = struct('code','IS802','lim',[150 150 250]);
A = ts_design_forces(P);  Cc = ts_code_check(A.m, A, co);  R = Cc.R;  g = A.m.grp;
str = max(R.uc(:), R.ut(:));
fprintf('present tower under IS 802 (Vd %.1f m/s): bare steel %.1f kg; largest strength utilisation %.3f (legs %.3f, horizontals %.3f, diagonals %.3f, arms %.3f), bolts %.3f, largest utilisation incl. slenderness %.3f\n', ...
    Vd, sum(A.m.L0(:).*A.m.area(:))*P.mat.rho, max(str), max(str(g==1)), max(str(g==2)), max(str(g==3)), max(str(g==5)), max(R.ub(:)), max(Cc.u));
[Ps, H] = ts_autosize(P, co);  ms = ts_build(Ps);
fprintf('IS 802 sizing of the same geometry: bare steel %.1f kg, %d cycles, converged %d, umax %.3f\n', sum(ms.L0(:).*ms.area(:))*Ps.mat.rho, numel(H.it), H.converged, H.it(end).umax);
