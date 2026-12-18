% p1_matlab_check  Repeat of five collapse analyses of paper 1 in MATLAB (cases 1, 14, 13, 12 and 15 of Table tab:cases).
%   Run on 13 Dec 2026 in MATLAB Online, MATLAB R2026b, with the TowerStudio3D
%   package in MATLAB Drive. Printed: case, lambda_u, lambda_1, lambda_cr, confirmed,
%   run time (s):
%     MLRES 1 7.8774 7.8774 7.7767 1 125.3     rigid joints, LC2                     (paper case 1)
%     MLRES 2 7.5180 7.5180 7.8101 1 163.8     slip at one end, LC2                  (paper case 14)
%     MLRES 3 7.1769 7.1769 7.8213 1 178.7     slip at both ends, LC2                (paper case 13)
%     MLRES 4 5.7424 5.1759 4.3872 1 193.9     rigid joints, LC3                     (paper case 12)
%     MLRES 5 5.5420 4.8884 4.1008 1 351.2     slip at both ends, LC3                (paper case 15)
%   Octave 10.3 (out/case*.mat): lambda_u 7.8774, 7.5180, 7.1769, 5.7427, 5.5422; lambda_1 and lambda_cr the same
%   to four decimals.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'TowerStudio3D'));
P = ts_default_spec();  m = ts_build(P);  L = ts_loads(m);
cs = {struct('slip','none'), struct('slip','one'), struct('slip','both'), struct('slip','none'), struct('slip','both')};
lc = [2 2 2 3 3];
out = zeros(5,6);
for i = 1:5
    pv = L.pw;  if lc(i) == 3, pv = L.pw + L.pb; end
    t = tic;
    R = ts_fe_collapse(m, L.pg, pv, cs{i}, struct('nstep',600));
    out(i,:) = [i R.lam_u R.lam_first R.lam_cr R.confirmed toc(t)];
    fprintf('MLRES %d %.4f %.4f %.4f %d %.1f\n', out(i,:));
end
