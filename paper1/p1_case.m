% Paper 1 study: one collapse case of the default 33 m tower (TowerStudio3D Advanced FE), CASE = 1..26.
% Saves the push-over path, dynamic checks, member table, deformed shapes and connector slip at the peak to
% caseNN.mat and a one-line summary to caseNN.txt (in OUTDIR).
here = fileparts(mfilename('fullpath'));  cdir = getenv('CODEDIR');  if isempty(cdir), cdir = fullfile(here, '..', 'TowerStudio3D'); end
addpath(cdir);  if exist('OCTAVE_VERSION', 'builtin'), addpath(fullfile(here, '..', 'octave_shims')); end  % MATLAB-only functions for Octave
warning('off','all');
ic = str2double(getenv('CASE'));  od = getenv('OUTDIR');  if isempty(od), od = '.'; end
r = {'slip','none'};  s = {'slip','both'};
% {name, FE options, load case (2 = wind, 3 = wind + broken wire), bolt-table change [column value], bar model}
C = { ...
 'rigid, 6 el/member, bows L/1000 signed by bending, eccentric, X bolted, redundants', struct(r{:}), 2, [], 0;   % 1
 'rigid, 4 elements/member',  struct(r{:},'nel',4),  2, [], 0;                                                  % 2
 'rigid, 8 elements/member',  struct(r{:},'nel',8),  2, [], 0;                                                  % 3
 'rigid, 10 elements/member', struct(r{:},'nel',10), 2, [], 0;                                                  % 4
 'rigid, perfect geometry',   struct(r{:},'imp',0),  2, [], 0;                                                  % 5
 'rigid, bows L/500',         struct(r{:},'imp',500), 2, [], 0;                                                 % 6
 'rigid, bows L/1000 outwards', struct(r{:},'bowdir','out'), 2, [], 0;                                          % 7
 'rigid, first buckling mode L/1000, both signs', struct(r{:},'impshape','mode'), 2, [], 0;                     % 8
 'rigid, concentric connections', struct(r{:},'ecc',false), 2, [], 0;                                           % 9
 'rigid, X diagonals not bolted at the crossing', struct(r{:},'xbolt',false), 2, [], 0;                         % 10
 'rigid, no redundant members', struct(r{:},'redundant',false), 2, [], 0;                                       % 11
 'rigid, LC3 wind + broken wire', struct(r{:}), 3, [], 0;                                                       % 12
 'slip at both ends (default)', struct(s{:}), 2, [], 0;                                                         % 13
 'slip at the first end only',  struct('slip','one'), 2, [], 0;                                                 % 14
 'slip at both ends, LC3 wind + broken wire', struct(s{:}), 3, [], 0;                                           % 15
 'bar model push-over, bolt slip (ASCE 10 capacities, K = 0.5)', struct(), 2, [], 1;                            % 16
 'slip at both ends, 4 elements/member', struct(s{:},'nel',4), 2, [], 0;                                        % 17
 'slip at both ends, 8 elements/member', struct(s{:},'nel',8), 2, [], 0;                                        % 18
 'slip at both ends, perfect geometry',  struct(s{:},'imp',0), 2, [], 0;                                        % 19
 'slip at both ends, hole clearance 0 mm', struct(s{:}), 2, [8 0], 0;                                           % 20
 'slip at both ends, hole clearance 1 mm', struct(s{:}), 2, [8 1], 0;                                           % 21
 'slip at both ends, hole clearance 3 mm', struct(s{:}), 2, [8 3], 0;                                           % 22
 'slip at both ends, tightening ratio 0.5 (slip load x2)', struct(s{:}), 2, [7 0.5], 0;                         % 23
 'slip at both ends, tightening ratio 1.0 (slip load x4)', struct(s{:}), 2, [7 1.0], 0;                         % 24
 'slip at both ends, no redundant members', struct(s{:},'redundant',false), 2, [], 0;                           % 25
 'bar model push-over, rigid joints (no bolt slip)', struct(), 2, [1 0], 1;                                     % 26
 'rigid, 4 el/member, load-step cap 0.10', struct(r{:},'nel',4), 2, [], 0;                                      % 27
 'rigid, 4 el/member, load-step cap 0.025', struct(r{:},'nel',4), 2, [], 0;                                     % 28
 'rigid, 4 el/member, no load-step cap', struct(r{:},'nel',4), 2, [], 0};                                       % 29
name = C{ic,1};  fo = C{ic,2};  lc = C{ic,3};  bt = C{ic,4};  isbar = C{ic,5};
P = ts_default_spec();
if ~isempty(bt), P.bolt.table(:, bt(1)) = bt(2); end
m = ts_build(P);  L = ts_loads(m);
pv = L.pw;  if lc == 3, pv = L.pw + L.pb; end
S = struct('case', ic, 'name', name, 'lc', lc, 'bolttable', P.bolt.table);
txt = sprintf('%s/case%02d.txt', od, ic);  fid = fopen([txt '.part'], 'w');
if ~isbar
    go = struct('nstep',600);
    if ic == 27, go.dlmax = 0.10; elseif ic == 28, go.dlmax = 0.025; elseif ic == 29, go.dlmax = Inf; end
    S.gopt = go;
    if strcmp(getenv('QUICK'),'1'), fo.nel = 2;  go = struct('nstep',15,'dynamic',false); end
    [R, fe, Rall] = ts_fe_collapse(m, L.pg, pv, fo, go);
    H = R.H;  kp = H.k_peak;
    [~, Rb] = ts_fe_react(fe, H.Speak);
    app = ts_fe_map(fe, m, L.pg) + H.lam(kp)*ts_fe_map(fe, m, pv);
    Ax = sum(app(fe.dofq==1));  Az = sum(app(fe.dofq==3));
    [~, ~, ~, out] = ts_fe_asm(fe, H.Speak);
    S.lam = R.lam;  S.u = R.u;  S.lam_u = R.lam_u;  S.lam_first = R.lam_first;  S.lam_cr = R.lam_cr;
    S.confirmed = R.confirmed;  S.collapsed = R.collapsed;  S.msg = R.msg;  S.reeq = R.reeq;  S.time = R.time;
    S.nloose = H.nloose;  S.k_peak = kp;  S.nsteps = numel(R.lam);
    S.dyn = R.dyn;
    S.lam_all = cellfun(@(x) x.lam_u, Rall);
    S.mem = R.mem;  S.fail = R.fail(1:min(40, numel(R.fail)));
    S.orig = fe.orig;  S.secname = fe.info.sec;  S.grp = fe.info.grp;  S.Lmem = fe.info.L;  S.area = fe.info.area;
    S.X0 = fe.X0;  S.nj = fe.nj;  S.n1 = fe.el.n1;  S.n2 = fe.el.n2;
    S.memnodes = arrayfun(@(k) fe.mem(k).nodes(:).', 1:fe.nm, 'UniformOutput', false);
    S.Upeak = H.Speak.U;  S.Uend = H.S.U;  S.ndof = fe.ndof;  S.ne = fe.ne;
    S.epel = max(out.ep, [], 1);  S.Nel = out.N(2,:);
    S.Rb = Rb;  S.Ax = Ax;  S.Az = Az;  S.B_lam = R.B.lam;
    if isfield(fe,'cn') && ~isempty(fe.cn)
        S.cn_mem = fe.cn.mem(:);  S.cn_J = fe.cn.J(:);  S.cn_slip = H.Speak.st.cd(:);  S.cn_N = out.link.cN(:);
        S.cn_Fy = m.Fy(fe.cn.mem(:));  S.cn_Vcap = m.Vcap(fe.cn.mem(:));  S.cn_Bcap = m.Bcap(fe.cn.mem(:));
    end
    if isempty(R.fail), R.fail = 1; end
    e1 = R.fail(1);  Npl = fe.info.area(e1)*fe.D.fy(1);
    dy = '';  for i = 1:numel(R.dyn), dy = sprintf('%s [dyn at %.4f: %s, %.0f s]', dy, R.dyn(i).lam, R.dyn(i).outcome, R.dyn(i).time); end
    for i = 1:size(R.reeq,1), dy = sprintf('%s [restart at %.4f: eq %d in %d it, res %.1e]', dy, R.reeq(i,:)); end
    nsl = NaN;  if isfield(S,'cn_slip'), nsl = sum(abs(S.cn_slip) > 1e-5); end
    fprintf(fid, '%-2d|%s|lam_u %.3f (all %s)|first peak %.3f|confirmed %d collapsed %d|%s|loose %d%s|lam_cr %.3f|u_peak %.0f mm|steps %d|%.1f s|DOF %d, %d el|gov piece %d = bar %d %s grp %d, N %.1f kN (N/Npl %.3f), bow %.1f mm, ep %.4f|next %s|slipping connectors at peak %d|base Fx %+.3f vs %.3f kN; Fz %+.3f vs %.3f kN\n', ...
        ic, name, R.lam_u, mat2str(S.lam_all, 4), R.lam_first, R.confirmed, R.collapsed, R.msg, H.nloose, dy, R.lam_cr, 1e3*R.u(kp), numel(R.lam), R.time, ...
        fe.ndof, fe.ne, e1, fe.orig(e1), fe.info.sec{e1}, fe.info.grp(e1), R.mem.N(e1)/1e3, R.mem.N(e1)/Npl, 1e3*R.mem.bow(e1), R.mem.epmax(e1), ...
        mat2str(fe.orig(R.fail(2:min(6,end))).'), nsl, sum(Rb(:,2))/1e3, Ax/1e3, sum(Rb(:,4))/1e3, Az/1e3);
else
    G = ts_static(m, zeros(m.ndof,1), L.pg, struct('mode','load','targets',1,'ds0',0.25,'dsmax',0.5));
    cdof = m.dofmap(m.topnode,1);  u0 = G.U(cdof,end);
    t0 = tic;
    B = ts_static(m, L.pg, L.pw, struct('mode','disp','targets',u0+0.6,'cdof',cdof,'u0',G.U(:,end),'st0',G.st,'ds0',0.01,'dsmax',0.02));
    tb = toc(t0);
    [lm, k] = max(B.lam);
    S.lam = B.lam;  S.u = B.ctrl - u0;  S.lam_u = lm;  S.k_peak = k;  S.events = B.events;  S.time = tb;  S.msg = B.msg;
    fprintf(fid, '%-2d|%s|max lam %.3f|top %.0f mm|%.1f s|%s|lam at the end %.3f, top %.0f mm|events %d\n', ...
        ic, name, lm, 1e3*(B.ctrl(k)-u0), tb, B.msg, B.lam(end), 1e3*(B.ctrl(end)-u0), numel(B.events));
end
fclose(fid);  rename([txt '.part'], txt);
save('-v7', sprintf('%s/case%02d.mat', od, ic), 'S');
