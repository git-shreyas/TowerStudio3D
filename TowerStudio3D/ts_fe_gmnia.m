function R = ts_fe_gmnia(fe, pg, pv, opt)
%TS_FE_GMNIA  Advanced (GMNIA) analysis of a tower FE model (ts_fe_tower): geometrically and materially nonlinear,
%   with imperfections, to collapse.
%   1) the permanent loads pg (FE DOFs; e.g. self-weight and wires) are applied in load control (factor 1);
%   2) the variable loads pv are then increased from zero by arc length (ts_fe_static) through the peak - the
%      collapse load factor lam_u - and down the post-collapse branch to opt.drop x peak.
%   Also returned: the eigenvalue buckling factor lam_cr on pv with pg in place (perfect, elastic structure,
%   linear pre-buckling: the classical estimate, which ignores yielding and imperfections) and member results at
%   the peak.
%   opt.lam_max (20), opt.dlam0 (0.1), opt.drop (0.8; 0.97 with opt.dynamic: the static path stops this far
%   below a peak), opt.dlmax (0.05: largest load-factor increment of a static step; longer steps can pass over a
%   member snap, or show one that shorter steps trace smoothly), opt.nstep (600), opt.cnode (node of the push-over curve,
%   default the highest joint), opt.dir (direction of the push-over displacement, default along the resultant of pv),
%   opt.buckle (true: also the eigenvalue buckling factor),
%   opt.dynamic (true): collapse under load control. The wind grows with time, so the tower collapses only when it
%   finds no equilibrium at all. At every peak of the static path (and wherever the arc length stalls) the load is
%   held opt.dover (0.002) above it and the tower is released in implicit dynamics (HHT-alpha, 5 % Rayleigh
%   damping, opt.tdyn = 3 periods of the first mode, from rest; opt.dyn_np (32) steps per period and opt.dyn_xi (0.05) damping ratio; a time step that does not converge is retried
%   with 2, 4, ... 64 sub-steps):
%     - it settles on a new equilibrium (a member snapped and the lattice redistributed): the static path is cut
%       at the peak and continues from the settled state, first brought to static equilibrium under the held load
%       by Newton iterations at that load (R.reeq: lam, converged, iterations, residual; at most opt.ndyn = 4 checks).
%       If Newton finds no static equilibrium there, the analysis continues in dynamics: from the settled motion
%       the load is raised by opt.dover at a time, each step ramped over one period of the first mode (which leaves
%       no free vibration of that mode) and then held as above, until the tower runs away (collapse confirmed),
%       stops converging, or opt.nramp (10) steps have settled. Each step is one more entry of R.dyn, and each
%       settled state one more point of the path;
%     - it runs away (moves at least as far again as its displacement at the peak, still moving): collapse
%       confirmed (R.confirmed).
%   Settled: the drift over the last period is below 5 % of the run's excursion or 1 % of the displacement at the
%   peak. A run still creeping slowly is extended by up to 3 more windows; otherwise the peak stays unconfirmed.
%   R.dyn(i): lam, outcome, t, du (push-over displacement during the run), u0, time. R.lam_first: the first peak
%   of the static path (first member snap); R.lam_u: the highest load the tower carried.
%   R.lam (variable-load factor per step), R.u (push-over displacement), R.lam_u (collapse factor), R.lam_cr,
%   R.G (state under pg), R.H (arc-length history), R.mem (member table at the peak: N [N], Mmax [N m], epmax
%   (largest plastic strain), bow (largest deviation from the chord of the member's ends [m], i.e. member buckling)),
%   R.fail (members that buckled or yielded at the peak, worst first), R.time [s].
if nargin < 4, opt = struct(); end
o = struct('lam_max',20,'dlam0',0.1,'dlmax',0.05,'drop',0.8,'nstep',600,'cnode',[],'dir',[],'buckle',true,'tol',1e-7, ...
           'dynamic',true,'dover',0.002,'tdyn',3,'ndyn',4,'nramp',10);
f = fieldnames(opt);  for i = 1:numel(f), o.(f{i}) = opt.(f{i}); end
t0 = tic;
if isempty(o.cnode), [~, o.cnode] = max(fe.X0(1:fe.nj,3)); end
if isempty(o.dir)
    rr = zeros(1,3);  for q = 1:3, d = fe.dof(:,q); ok = d > 0; rr(q) = sum(pv(unique(d(ok)))); end
    o.dir = rr/max(norm(rr), eps);
end
R = struct('lam_cr', NaN);
if o.buckle
    try, B = ts_fe_buckle(fe, pv, 3, pg);  R.lam_cr = B.lam(1);  R.phi_cr = B.phi(:,1); catch, end
end
% 1) permanent loads
if norm(pg) > 0
    G = ts_fe_static(fe, zeros(fe.ndof,1), pg, struct('method','load','lam_max',1,'dlam0',0.5,'tol',o.tol,'store',false));
    if ~G.ok || abs(G.lam(end) - 1) > 1e-9, error('ts_fe_gmnia:perm','The structure fails under the permanent loads (%s).', G.msg); end
    SG = G.S;
else
    SG = ts_fe_state(fe);
end
R.G = SG;
% 2) variable loads to collapse
cd = fe.dof(o.cnode,1:3);  [~, q] = max(abs(o.dir));  cdof = cd(q);
dr = o.drop;  if o.dynamic, dr = max(o.drop, 0.97); end     % with the dynamic checks a peak is enough
sopt = struct('method','arc','lam_max',o.lam_max,'dlam0',o.dlam0,'dlmax',o.dlmax,'drop',dr,'nstep',o.nstep,'S0',SG, ...
              'cdof',cdof,'tol',o.tol);
H = ts_fe_static(fe, pg, pv, sopt);
ok = cd > 0;  ug = ts_fe_dofvec(fe, SG);
dropped = @(H) any(H.lam(H.k_peak:end) < H.lam_peak*(1 - 1e-3));
R.lam_first = H.lam_peak_fit;
% 3) collapse under load control: dynamic check at every peak (or stall) of the static path
R.dyn = struct('lam',{},'outcome',{},'t',{},'du',{},'u0',{},'time',{});  runaway = false;  R.reeq = zeros(0,4);
while o.dynamic && numel(R.dyn) < o.ndyn
    if dropped(H), k1 = H.k_peak;  S1 = H.Speak;
    elseif ~H.ok, k1 = numel(H.lam);  S1 = H.S;
    else, break; end                                       % reached lam_max or the step limit
    u0 = (H.a(cd(ok),k1) - ug(cd(ok))).'*o.dir(ok).';
    D = dynsnap(fe, pg, pv, S1, H.lam(k1)*(1 + o.dover), cd(ok), o.dir(ok), o, u0);
    R.dyn(end+1) = rmfield(D, {'S','v','acc'});
    if strncmp(D.outcome, 'ran away', 8), runaway = true;  break; end
    if ~strncmp(D.outcome, 'settled', 7), break; end        % dynamics stopped or undecided: unconfirmed
    so = sopt;  so.S0 = D.S;  so.lam0 = D.lam;  so.nstep = 1;  so.equil0 = true;   % the end of a dynamic run is
    E = ts_fe_static(fe, pg, pv, so);                       % not a static equilibrium: Newton at the held load
    R.reeq(end+1,:) = [D.lam, E.eq0.ok, E.eq0.nit, E.eq0.res];
    if ~E.eq0.ok                                            % no static equilibrium near it: continue in dynamics
        [H2, Dr] = dynramp(fe, pg, pv, D, cd(ok), o.dir(ok), ug(cd(ok)), cdof, o);
        R.dyn = [R.dyn, Dr];  H = joinpath(cutpath(H, k1), H2);
        runaway = ~isempty(Dr) && strncmp(Dr(end).outcome, 'ran away', 8);
        break
    end
    so.S0 = E.S;  so.equil0 = false;  so.nstep = max(10, o.nstep - k1);  so.dlam0 = 0.02*D.lam;
    H2 = ts_fe_static(fe, pg, pv, so);  H2.nloose = H2.nloose + E.nloose;
    H = joinpath(cutpath(H, k1), H2);
end
R.lam = H.lam;  R.u = (H.a(cd(ok),:) - ug(cd(ok))).'*o.dir(ok).';
R.u = R.u(:).';
R.lam_u = H.lam_peak_fit;  R.k_u = H.k_peak;  R.H = H;
R.confirmed = runaway;
R.collapsed = runaway || (dropped(H) && (~o.dynamic || isempty(R.dyn) || ~strncmp(R.dyn(end).outcome, 'settled', 7)));
R.msg = H.msg;
if runaway
    R.msg = sprintf('collapse confirmed: at %.4g x the variable loads the tower %s', R.dyn(end).lam, R.dyn(end).outcome);
elseif ~isempty(R.dyn)
    R.msg = sprintf('%s; last dynamic check at %.4g: %s', H.msg, R.dyn(end).lam, R.dyn(end).outcome);
end
R.mem = memtab(fe, H.Speak);
[~, ord] = sort(R.mem.bow./fe.info.L*1000 + 1e3*R.mem.epmax, 'descend');
R.fail = ord(R.mem.bow(ord)./fe.info.L(ord) > 3/1000 | R.mem.epmax(ord) > 0);
R.time = toc(t0);
end

function D = dynsnap(fe, pg, pv, S0, lamd, cd, dir, o, u0, st)
% implicit dynamics under the constant load pg + lamd*pv from the state S0 (at rest); with st (lam, v, acc):
% from that motion, the load ramped from st.lam to lamd over the first period and then held for opt.tdyn periods
t0 = tic;
[~, K0] = ts_fe_asm(fe, ts_fe_state(fe));  Mo = ts_fe_modal(fe, K0, 1);  f1 = Mo.f(1);  T1 = 1/f1;
np = 32;  if isfield(o,'dyn_np'), np = o.dyn_np; end  % steps per period of the first mode
xi = 0.05;  if isfield(o,'dyn_xi'), xi = o.dyn_xi; end  % Rayleigh damping ratio at f1 and 5 f1
t = 0:T1/np:o.tdyn*T1;
dopt = struct('xi',xi,'fr',[f1 5*f1],'S0',S0,'rec',cd,'alpha',-0.05,'a0',zeros(fe.ndof,1),'nsub',[2 4 8 16 32 64]);
if nargin < 10
    Rd = ts_fe_dynamic(fe, pg + lamd*pv, pv, [], t, dopt);
else
    dopt.v0 = st.v;  dopt.a0 = st.acc;  tr = 0:T1/np:(o.tdyn + 1)*T1;
    Rd = ts_fe_dynamic(fe, pg, pv, @(x) st.lam + (lamd - st.lam)*min(x/T1, 1), tr, dopt);
end
u = (Rd.u.'*dir.').';  tt = Rd.t;
for ext = 1:3                                              % still creeping with a small excursion: run on
    if ~Rd.ok || numel(u) <= np, break; end
    drift = abs(u(end) - u(end-np));  du = u - u(1);
    if drift <= max(0.05*max(abs(du)), 0.01*abs(u0)) || max(abs(du)) >= abs(u0), break; end
    dopt.S0 = Rd.S;  dopt.v0 = Rd.v;  dopt.a0 = Rd.acc;
    Rd = ts_fe_dynamic(fe, pg + lamd*pv, pv, [], t, dopt);
    u = [u, (Rd.u(:,2:end).'*dir.').'];  tt = [tt, tt(end) + Rd.t(2:end)];
end
t = tt;  du = u - u(1);
D = struct('lam', lamd, 'outcome', '', 't', t, 'du', du, 'u0', u0, 'time', 0, 'S', Rd.S, 'v', Rd.v, 'acc', Rd.acc);
% settled: the drift over the last period is small against the run's own excursion or against the displacement
% the tower already has (u0); ran away: still moving and already as far again as u0 at constant load
drift = Inf;  if numel(u) > np, drift = abs(u(end) - u(end-np)); end
big = max(abs(du)) >= abs(u0);
if ~Rd.ok && ~big
    D.outcome = sprintf('dynamic run stopped: %s', Rd.msg);
elseif Rd.ok && drift <= max(0.05*max(abs(du)), 0.01*abs(u0))
    D.outcome = sprintf('settled (%+.0f mm)', round(1e3*du(end)) + 0);
elseif big
    D.outcome = sprintf('ran away: +%.0f mm in %.2f s at constant load%s', 1e3*max(abs(du)), t(end), ...
                        tern(Rd.ok, '', ' (then the run stopped converging)'));
else
    D.outcome = sprintf('undecided: still moving after %.2f s, +%.0f mm', t(end), 1e3*max(abs(du)));
end
D.time = toc(t0);
end

function [H, Dr] = dynramp(fe, pg, pv, D, cd, dir, ugc, c, o)
% dynamic continuation from the settled end D of a dynamic check (see the help): H is the load-control path of
% the settled states, from D on; Dr the dynamic runs
Dr = struct('lam',{},'outcome',{},'t',{},'du',{},'u0',{},'time',{});
S = D.S;  st = struct('lam', D.lam, 'v', D.v, 'acc', D.acc);
H = pathpt(fe, [], S, D.lam, c);
for i = 1:o.nramp
    a = ts_fe_dofvec(fe, S);  u0 = (a(cd) - ugc).'*dir.';
    Di = dynsnap(fe, pg, pv, S, st.lam*(1 + o.dover), cd, dir, o, u0, st);
    Dr(end+1) = rmfield(Di, {'S','v','acc'});              %#ok<AGROW>
    if ~strncmp(Di.outcome, 'settled', 7), break; end
    S = Di.S;  st = struct('lam', Di.lam, 'v', Di.v, 'acc', Di.acc);
    H = pathpt(fe, H, S, Di.lam, c);
end
H.msg = sprintf('no static equilibrium after the dynamic check at %.4g; load raised in dynamics', D.lam);
end

function H = pathpt(fe, H, S, lam, c)
% add a settled dynamic state to a load-control path (fields as ts_fe_static)
[~, ~, ~, out] = ts_fe_asm(fe, S);  a = ts_fe_dofvec(fe, S);
N = mean(out.N,1).';  Mx = max(sqrt(out.Mz.^2 + out.My.^2),[],1).';  ep = max(out.ep,[],1).';
if isempty(H)
    H = struct('lam', lam, 'uc', a(c), 's', 0, 'nit', 0, 'a', a, 'N', N, 'Mx', Mx, 'ep', ep, 'S', S, 'Speak', S, ...
               'lam_peak', lam, 'k_peak', 1, 'lam_peak_fit', lam, 'lam_lim', NaN, 'k_lim', 0, 'msg', '', 'ok', true, ...
               'nfail', 0, 'nloose', 0, 'out', out);
    return
end
H.s(end+1) = H.s(end) + norm(a - H.a(:,end));  H.lam(end+1) = lam;  H.uc(end+1) = a(c);  H.nit(end+1) = 0;
H.a(:,end+1) = a;  H.N(:,end+1) = N;  H.Mx(:,end+1) = Mx;  H.ep(:,end+1) = ep;  H.S = S;  H.out = out;
if lam > H.lam_peak, H.lam_peak = lam;  H.lam_peak_fit = lam;  H.Speak = S;  H.k_peak = numel(H.lam); end
end

function s = tern(c, a, b)
if c, s = a; else, s = b; end
end

function H = cutpath(H, k)
% keep steps 1..k of an arc-length history (the static branch beyond a peak is not followed under load control)
H.lam = H.lam(1:k);  H.uc = H.uc(1:k);  H.nit = H.nit(1:k);  H.s = H.s(1:k);
if ~isempty(H.a), H.a = H.a(:,1:k);  H.N = H.N(:,1:k);  H.Mx = H.Mx(:,1:k);  H.ep = H.ep(:,1:k); end
if H.k_lim > k, H.k_lim = 0;  H.lam_lim = NaN; end
end

function H = joinpath(H, H2)
% append the arc-length history H2 (restarted after a dynamic snap) to H
k0 = numel(H.lam);
H.lam = [H.lam, H2.lam];  H.uc = [H.uc, H2.uc];  H.nit = [H.nit, H2.nit];
H.s = [H.s, H.s(end) + H2.s];
if ~isempty(H.a), H.a = [H.a, H2.a];  H.N = [H.N, H2.N];  H.Mx = [H.Mx, H2.Mx];  H.ep = [H.ep, H2.ep]; end
if H2.lam_peak > H.lam_peak
    H.lam_peak = H2.lam_peak;  H.Speak = H2.Speak;  H.k_peak = k0 + H2.k_peak;  H.lam_peak_fit = H2.lam_peak_fit;
end
if isnan(H.lam_lim) && ~isnan(H2.lam_lim), H.lam_lim = H2.lam_lim;  H.k_lim = k0 + H2.k_lim; end
H.S = H2.S;  H.out = H2.out;  H.msg = H2.msg;  H.ok = H2.ok;
H.nfail = H.nfail + H2.nfail;  H.nloose = H.nloose + H2.nloose;
end

function T = memtab(fe, S)
[~, ~, ~, out] = ts_fe_asm(fe, S);
nm = fe.nm;  N = zeros(nm,1);  Mx = N;  ep = N;  bw = N;
for k = 1:nm
    e = fe.mem(k).els;
    N(k) = mean(out.N(2,e));
    Mx(k) = max(max(sqrt(out.Mz(:,e).^2 + out.My(:,e).^2)));
    ep(k) = max(max(out.ep(:,e)));
    nd = fe.mem(k).nodes;  xi = fe.mem(k).xi(:);
    Xc = fe.X0(nd,:) + S.U(nd,:);  X0 = fe.X0(nd,:);
    dv = Xc - ((1 - xi).*Xc(1,:) + xi.*Xc(end,:));  d0 = X0 - ((1 - xi).*X0(1,:) + xi.*X0(end,:));
    bw(k) = max(sqrt(sum((dv - d0).^2,2)));                 % additional bow under load
end
T = struct('N', N, 'Mmax', Mx, 'epmax', ep, 'bow', bw);
end
