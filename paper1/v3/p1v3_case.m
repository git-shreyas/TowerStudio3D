% Paper 1, v3 (revision after the second mock review): extra collapse cases, CASE = 31..43, run like p1_case.m.
% 31-32 larger free travel; 33-34 softer hole bearing; 35 dynamic check with a finer time step and lighter
% damping; 36 load-step cap halved for the slip model; 41-43 the same geometry sized to IS 802 (out/sized.mat,
% from p1v3_size.m) under the same wind as the study tower.
here = fileparts(mfilename('fullpath'));  repo = getenv('REPO');  if isempty(repo), repo = fullfile(here, '..', '..'); end
cdir = fullfile(repo, 'TowerStudio3D');
addpath(cdir);  if exist('OCTAVE_VERSION', 'builtin'), addpath(fullfile(repo, 'octave_shims')); end
warning('off','all');
ic = str2double(getenv('CASE'));  od = getenv('OUTDIR');  if isempty(od), od = fullfile(here, 'out'); end
r = {'slip','none'};  s = {'slip','both'};
% {name, FE options, bolt-table change [column value], hole-bearing stiffness per bolt (N/m, [] = default), sized tower, gmnia options}
C = cell(43, 6);
C(31,:) = {'slip at both ends, hole clearance 4 mm (delta_0 = 2 mm)', struct(s{:}), [8 4], [], 0, struct()};
C(32,:) = {'slip at both ends, hole clearance 5 mm (delta_0 = 2.5 mm)', struct(s{:}), [8 5], [], 0, struct()};
C(33,:) = {'slip at both ends, clearance 0, bearing 0.5e8 N/m per bolt', struct(s{:}), [8 0], 0.5e8, 0, struct()};
C(34,:) = {'slip at both ends, clearance 2 mm, bearing 0.5e8 N/m per bolt', struct(s{:}), [], 0.5e8, 0, struct()};
C(35,:) = {'rigid, 4 el/member, dynamic check 256 steps per period, 1% damping', struct(r{:},'nel',4), [], [], 0, struct('dyn_np',256,'dyn_xi',0.01)};
C(36,:) = {'slip at both ends, 4 el/member, load-step cap 0.025', struct(s{:},'nel',4), [], [], 0, struct('dlmax',0.025)};
C(41,:) = {'IS 802-sized tower, rigid', struct(r{:}), [], [], 1, struct()};
C(42,:) = {'IS 802-sized tower, slip at both ends', struct(s{:}), [], [], 1, struct()};
C(43,:) = {'IS 802-sized tower, slip at one end', struct('slip','one'), [], [], 1, struct()};
name = C{ic,1};  fo = C{ic,2};  bt = C{ic,3};  kb = C{ic,4};  isz = C{ic,5};  gx = C{ic,6};  lc = 2;  isbar = 0;
P = ts_default_spec();
if isz
    Z = load(fullfile(here, 'out', 'sized.mat'));
    for fn = {'lev','pan','armsec','cap'}, P.(fn{1}) = Z.Ps.(fn{1}); end
end
if ~isempty(bt), P.bolt.table(:, bt(1)) = bt(2); end
if ~isempty(kb), P.bolt.kbear = kb; end
m = ts_build(P);  L = ts_loads(m);
pv = L.pw;  if lc == 3, pv = L.pw + L.pb; end
S = struct('case', ic, 'name', name, 'lc', lc, 'bolttable', P.bolt.table, 'kbear', P.bolt.kbear, 'sized', isz);
txt = sprintf('%s/case%02d.txt', od, ic);  fid = fopen([txt '.part'], 'w');
if ~isbar
    go = struct('nstep',600);  f = fieldnames(gx);  for q = 1:numel(f), go.(f{q}) = gx.(f{q}); end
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
