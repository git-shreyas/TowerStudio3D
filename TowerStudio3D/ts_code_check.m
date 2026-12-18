function C = ts_code_check(m, A, opt, varargin)
%TS_CODE_CHECK  Member and bolt checks of a lattice tower to a design code, from the member forces of
%   ts_design_forces (envelope over the load combinations).
%     C = ts_code_check(m, A, opt)          m = model (ts_build), A = ts_design_forces result (A.m is used if m = [])
%   opt.code   'IS802'   IS 802 (Part 1/Sec 2):2016 (slenderness limits as printed in cl. 6.3), IS 802 (Part 2) spacing
%              'ASCE10'  ASCE 10-15
%              'EN50341' EN 50341-1:2012 with EN 1993-3-1 Annex G (compression), EN 1993-1-1 and EN 1993-1-8
%   opt.e1, opt.p1   end distance and bolt pitch along the member, in hole diameters d0 (default 1.5 and 3.0)
%   opt.gM           EN partial factors [gM0 gM1 gM2] (default [1.00 1.00 1.25], EN 50341-1 7.3.6.1 recommended)
%   opt.threads      true: bolt threads in the shear plane (default false: threads kept out by detailing)
%   opt.painted      IS 802 minimum thickness for painted (instead of galvanized) members (default false)
%   opt.tmin         [legs others] minimum thickness, mm (default from the code; EN 50341-1 sets none)
%   opt.redundant    logical per member: redundant members (default: design groups named HIP... or RED...)
%   opt.lim          [legs others redundant] slenderness limits (default from the code: IS 802 150 150 250,
%                    ASCE 10 150 200 250, EN 120 180 250; IS 802:1992 had 120 for legs, 200 for others)
%
%   What is checked, for every member (forces are axial; the codes' effective-slenderness rules cover the normal
%   framing eccentricities of bolted angles, so end moments of continuous legs are not combined):
%     compression   effective slenderness and local buckling of the angle leg (IS 802 5.2 / 6.1; ASCE 10-15 3.6,
%                   3.7; EN 1993-3-1 G.1-G.2 with EN 1993-1-1 curve b and the effective area of class 4 legs)
%     tension       net (effective) area of the bolted leg, shear lag and block tearing where the code has them
%     bolts         shear, bearing (and ASCE end distance / pitch, EN end / edge factors) of the end connection
%     slenderness   KL/r (IS 802, ASCE 10) or L/i (EN) against the limit for legs, other members, redundants
%     detailing     maximum w/t (25), minimum thickness, flange wide enough for the bolt (edge distances)
%   Legs are taken as spliced through both angle legs (one hole in each leg for the net section); their splices
%   are not checked. Other members are connected through one leg by a single row of bolts (P.bolt.table: bolt
%   diameter, grade, shear planes, hole clearance, gusset thickness and strength; bolts per end from the model).
%
%   C.T     member table (cell, first row = headings);  C.G  design-group table;  C.u  governing utilisation per
%   member;  C.ok  all members pass;  C.R  every computed quantity per member;  C.notes  assumptions used.
%   This is a computer check of the modelled members against the formulas listed; the engineer of record has to
%   confirm the code edition, the national annex and every assumption before using it for a real tower.
%
%   Internal use by ts_autosize:  D = ts_code_check('data', m, opt)   member data;  S = ts_code_check('sec', m)
%                                 R = ts_code_check('eval', D, S, Nmax, Nmin, mat, opt)
if ischar(m)
    switch m
        case 'data', C = memData(A, fillopt(opt));
        case 'sec',  C = secArrays(A);
        case 'opt',  C = fillopt(A);
        case 'eval', o = fillopt(varargin{4});  C = evalCode(o.code, A, opt, varargin{1:3}, o);
        otherwise, error('ts_code_check:op','Unknown operation "%s".', m);
    end
    return
end
if nargin < 3, opt = struct(); end
if isempty(m), m = A.m; end
opt = fillopt(opt);
D = memData(m, opt);
S = secArrays(m);
Nmax = max(A.N, [], 2);  Nmin = min(A.N, [], 2);
[~, kt] = max(A.N, [], 2);  [~, kc] = min(A.N, [], 2);
R = evalCode(opt.code, D, S, Nmax, Nmin, m.P.mat, opt);
nb = m.nb;
% bolts needed per end for every bolted member (same section, same bolt size)
need = nan(nb,1);  Nabs = max(abs(Nmax), abs(Nmin));
todo = find(D.boltchk & Nabs > 0);
for n = 1:12
    if isempty(todo), break; end
    D2 = D;  D2.nb(:) = n;
    R2 = evalCode(opt.code, D2, S, Nmax, Nmin, m.P.mat, opt);
    okn = R2.ub(todo) <= 1 & (R2.ut(todo) <= 1 | Nmax(todo) <= 0);
    need(todo(okn)) = n;  todo = todo(~okn);
end
R.need = need;
R.combT = A.names(kt(:)).';  R.combC = A.names(kc(:)).';
R.combT(Nmax <= 0) = {'-'};  R.combC(Nmin >= 0) = {'-'};
C.R = R;  C.u = R.gov;  C.ok = all(R.gov <= 1 + 1e-9 & R.flagok);  C.code = opt.code;  C.opt = opt;
C.title = codeTitle(opt.code);  C.notes = notes(opt);  C.analysis = A.analysis;
% member table
gname = {'leg','horizontal','diagonal','plan','arm'};
sl = 'KL/r';  if strcmp(opt.code,'EN50341'), sl = 'L/i'; end
H = {'Member','Joints','Type','Design group','Section','L (m)','Lu (m)',sl,'Limit','N+ (kN)','Comb.','N- (kN)','Comb.', ...
     'Pc (kN)','Pt (kN)','Bolts','Pb (kN)','u comp','u tens','u bolt','u slend','Util','Governs','Status'};
T = cell(nb+1, numel(H));  T(1,:) = H;
for e = 1:nb
    bs = '-';  if D.boltchk(e), bs = sprintf('%dxM%g', D.nb(e), D.d(e)); end
    T(e+1,:) = {e, sprintf('%d-%d', m.conn(e,1), m.conn(e,2)), gname{min(m.grp(e),5)}, m.dg{e}, m.secname{e}, ...
        r3(m.L0(e)), r3(D.Lu(e)), round(R.slv(e)), R.lim(e), r1(max(Nmax(e),0)/1e3), R.combT{e}, r1(min(Nmin(e),0)/1e3), R.combC{e}, ...
        r1(R.Pc(e)/1e3), r1(R.Pt(e)/1e3), bs, r1(R.Pb(e)/1e3), r3(R.uc(e)), r3(R.ut(e)), r3(R.ub(e)), r3(R.slr(e)), ...
        r3(R.gov(e)), R.govname{e}, R.status{e}};
end
C.T = T;
% design-group table
ng = numel(m.dgname);
HG = {'Design group','Members','Section','Max N+ (kN)','Max N- (kN)','Util','Governs','Member','Bolts per end','Bolts needed','Status'};
G = cell(ng+1, numel(HG));  G(1,:) = HG;  C.gu = zeros(ng,1);  C.gok = true(ng,1);
for k = 1:ng
    sel = find(m.dgid == k);
    [u, j] = max(R.gov(sel));  e = sel(j);
    secs = unique(m.secname(sel));  ss = strjoin(secs(:).', ', ');
    bs = '-';  bn = '-';
    bc = sel(D.boltchk(sel));
    if ~isempty(bc)
        bs = sprintf('%d x M%g', max(D.nb(bc)), D.d(bc(1)));
        nn = max(need(bc));  if isnan(nn), bn = '> 12'; else, bn = sprintf('%d', nn); end
        if all(isnan(need(bc)) & ~(Nabs(bc) > 0)), bn = '-'; end
    end
    st = 'OK';  okk = all(R.gov(sel) <= 1 + 1e-9 & R.flagok(sel));
    if ~okk, st = 'FAIL'; end
    C.gu(k) = u;  C.gok(k) = okk;
    G(k+1,:) = {m.dgname{k}, numel(sel), ss, r1(max([Nmax(sel); 0])/1e3), r1(min([Nmin(sel); 0])/1e3), r3(u), R.govname{e}, e, bs, bn, st};
end
C.G = G;
C.mass = m.steel_mass;
end

% ======================================================================================== member data
function D = memData(m, opt)
P = m.P;  mat = P.mat;  grp = m.grp(:);  col = @(v) reshape(v, [], 1);
D.L0 = m.L0(:);  D.Lu = m.Kfac(:).*m.L0(:);
dg = m.dg(:);
has = @(pat) ~cellfun(@isempty, regexp(upper(dg), pat, 'once'));
D.isleg = grp == 1 | has('^PEAK[-_]LEG');
bot = has('[-_]BOT$');  top = has('[-_]TOP$');
D.leglim = D.isleg | bot;                                  % IS 802: legs, earthwire peak, lower cross-arm chords
D.chord = bot | top;                                       % EN 1993-3-1: legs and chords
red = has('^(HIP|RED)');
if ~isempty(opt.redundant), red = red | logical(opt.redundant(:)); end
D.red = red & ~D.isleg;
D.ecc = col(mat.ecc(grp));  D.restr = col(mat.restr(grp));
row = P.bolt.table(grp,:);
D.d = row(:,2);  D.grade = row(:,3);  D.ns = row(:,5);  D.cl = row(:,8);  D.tp = row(:,9);  D.fup = row(:,10);
nbm = m.nbolt(:);  q = isnan(nbm) | nbm <= 0;  nbm(q) = row(q,4);
D.nb = max(1, round(nbm));
D.boltchk = ~D.isleg;
end

function S = secArrays(m)
SL = m.SL(m.sec);
S = struct('A', m.area(:), 'rv', m.rv(:), 'b1', m.b1(:), 'b2', m.b2(:), 't', m.tsec(:), ...
           'wt', reshape([SL.wt],[],1), 'isangle', logical(m.isang(:)));
end

function opt = fillopt(opt)
def = struct('code','IS802','e1',1.5,'p1',3.0,'gM',[1.0 1.0 1.25],'threads',false,'painted',false,'tmin',[], ...
             'redundant',[],'lim',[]);
f = fieldnames(def);
for i = 1:numel(f), if ~isfield(opt, f{i}) || isempty(opt.(f{i})), opt.(f{i}) = def.(f{i}); end, end
c = upper(strrep(strrep(opt.code,' ',''),'-',''));
if strncmp(c,'IS',2), opt.code = 'IS802'; elseif strncmp(c,'ASCE',4), opt.code = 'ASCE10';
elseif strncmp(c,'EN',2) || strncmp(c,'EC',2), opt.code = 'EN50341';
else, error('ts_code_check:code','Unknown design code "%s" (IS802, ASCE10 or EN50341).', opt.code); end
end

function t = codeTitle(code)
switch code
    case 'IS802',  t = 'IS 802 (Part 1/Sec 2):2016, IS 802 (Part 2)';
    case 'ASCE10', t = 'ASCE 10-15';
    otherwise,     t = 'EN 50341-1:2012 with EN 1993-3-1 Annex G, EN 1993-1-1 and EN 1993-1-8';
end
end

function s = notes(opt)
s = {};
switch opt.code
    case 'IS802'
        li = [150 150 250];  if ~isempty(opt.lim), li = opt.lim; end
        s{end+1} = 'Compression: Fa = (1 - 0.5 (KL/r / Cc)^2) Fcr for KL/r <= Cc, else pi^2 E / (KL/r)^2, Cc = pi sqrt(2E/Fcr), E = 200 000 MPa (cl. 5.2.2); Fcr from b/t of the angle leg (cl. 5.2.2.1); KL/r from cl. 6.1 with the end eccentricity and restraint of the member group.';
        s{end+1} = 'Tension: angles connected by one leg on the effective area A1 + k A2, k = 3 A1 / (3 A1 + A2) (cl. 9.1); legs on the net area with one hole in each angle leg (cl. 5.1).';
        s{end+1} = 'Bolts: shear on the nominal area and bearing as in Table 1 (property classes 4.6, 5.6, 5.8, 8.8; other classes scaled with the ultimate strength), bearing on the member min(2 fy, 1.5 fu).';
        s{end+1} = sprintf('Slenderness limits KL/r: legs, peak legs and lower cross-arm chords %g, other members carrying computed stresses %g, redundant members %g (cl. 6.3 of the 2016 edition: 150, 150 and 250; check any amendment in force). Minimum thickness: legs 5 mm, others 4 mm galvanized (6 / 5 mm painted). b/t <= 25.', li);
    case 'ASCE10'
        s{end+1} = 'Compression: Fa = (1 - 0.5 (KL/r / Cc)^2) Fcr or pi^2 E / (KL/r)^2 (eq. 3.6-1 to 3.6-3), Fcr from w/t (eq. 3.7-1 to 3.7-3), KL/r from eq. 3.7-4 to 3.7-13 (legs L/r; one-bolt ends count as unrestrained, 3.7.4.5). No resistance factor (loads are design factored loads, 2.1).';
        s{end+1} = 'Tension: legs Fy on the net area (3.10.1); one-leg connections 0.9 Fy on the net area (3.10.2) and rupture 0.6 Av Fu + At Fy (eq. 3.10-1); hole + 1.6 mm for the net width (punched holes).';
        s{end+1} = 'Bolts: shear 0.62 Fu,bolt on the shank (4.3.2), bearing 1.5 Fu d t (4.4), end distance and pitch limits on the bolt force (eq. 4.5-1, 4.5-5).';
        s{end+1} = 'Slenderness limits: legs L/r 150, other members KL/r 200, redundant members KL/r 250 (3.4). Minimum thickness 3 mm (3.3). w/t <= 25.';
    otherwise
        s{end+1} = sprintf('Partial factors gM0 = %.2f, gM1 = %.2f, gM2 = %.2f (EN 50341-1 7.3.6.1; check the national annex).', opt.gM);
        s{end+1} = 'Compression: N_b,Rd = eta chi A_eff fy / gM1 (EN 1993-3-1 G.1), buckling curve b (alpha = 0.34), lambda_eff = k lambda_bar (G.2; Table G.1 legs k = 0.8 + lambda_bar/10 within 0.9..1.0; Table G.2 bracing lambda_eff = 0.35 + 0.7 lambda_bar about v-v), eta = 0.8 for one bolt at each end; effective area of class 4 legs from EN 1993-1-5 (both legs, conservative).';
        s{end+1} = 'Tension: min(A fy / gM0, net section) with EN 1993-1-8 3.10.3 (one bolt 2 (e2 - 0.5 d0) t fu / gM2, two bolts beta2, three or more beta3) and block tearing 3.10.2(3); legs 0.9 A_net fu / gM2 with one hole in each angle leg.';
        s{end+1} = 'Bolts: EN 1993-1-8 Table 3.4 shear and bearing (k1, alpha_b from e1, e2, p1), single-lap limit 1.5 fu d t / gM2 (3.6.1(10)); group rule of EN 1993-1-8 3.7.';
        s{end+1} = 'Slenderness limits L/i: legs and arm chords 120, primary bracing 180, secondary (redundant) bracing 250 (EN 1993-3-1 H.2, EN 50341-1 J.4.3).';
end
s{end+1} = sprintf('Detailing assumed for every connection (change it in the Design tab): one row of bolts in the connected leg, end distance %.1f d0, pitch %.1f d0, bolt line in the middle of the flat of the connected (longer) leg; hole d0 = d + clearance of the bolt table.', opt.e1, opt.p1);
if opt.threads, s{end+1} = 'Bolt threads are in the shear plane (tensile stress area used for shear).';
else, s{end+1} = 'Bolt threads are kept out of the shear plane (shank area used for shear).'; end
s{end+1} = 'Unbraced length Lu = K L with the K of the member (or of its group in Material & sections); the check is about the minor principal (v-v) axis of the angle. Buckling about a geometric axis over a longer system length (for example out of the plane of X bracing) is not checked separately: set K for it.';
end

% ======================================================================================== the code formulas
function R = evalCode(code, D, S, Nmax, Nmin, mat, opt)
n = numel(D.L0);  col = @(v) v(:).*ones(n,1);
fy = mat.fy/1e6;  fu = mat.fu/1e6;
Am = col(S.A)*1e6;  ang = logical(col(S.isangle));
t = col(S.t)*1e3;  b1 = col(S.b1)*1e3;  b2 = col(S.b2)*1e3;  rv = col(S.rv)*1e3;  bt = col(S.wt);  bt(~ang) = 0;
bc = max(b1,b2);  bo = min(b1,b2);
Lr = D.Lu(:)*1e3./rv;
d = D.d(:);  d0 = d + D.cl(:);  nb = D.nb(:);  ns = D.ns(:);  tp = D.tp(:);  fup = D.fup(:);  fub = gradeFub(D.grade(:));
e1 = opt.e1*d0;  p1 = opt.p1*d0;
e2 = (bc - t)/2;                                           % bolt line in the middle of the flat of the connected leg
ta = t;  ta(~ang) = tp(~ang);
leg = logical(D.isleg(:));  red = logical(D.red(:));
Nt = max(Nmax(:),0);  Nc = max(-Nmin(:),0);  Nabs = max(Nt,Nc);
R = struct();  R.Lr = Lr;
switch code
    case {'IS802','ASCE10'}
        if strcmp(code,'IS802')
            E = 2e5;  wl = 210/sqrt(fy);  wu = 378/sqrt(fy);
            Fcr = fy*ones(n,1);  k1 = bt > wl & bt <= wu;  Fcr(k1) = (1.677 - 0.677*bt(k1)/wl)*fy;
            k2 = bt > wu;  Fcr(k2) = 65550./bt(k2).^2;
        else
            E = 29000*6.894757;  Psi = 2.62;  wl = 80*Psi/sqrt(fy);  wu = 144*Psi/sqrt(fy);
            Fcr = fy*ones(n,1);  k1 = bt > wl & bt <= wu;  Fcr(k1) = (1.677 - 0.677*bt(k1)/wl)*fy;
            k2 = bt > wu;  Fcr(k2) = 0.0332*pi^2*E./bt(k2).^2;
        end
        % effective slenderness (IS 802 6.1 = ASCE 10-15 3.7.4)
        rs = D.restr(:);  rs(nb < 2) = 0;                  % one bolt: no rotational restraint
        KLr = Lr;  lo = Lr <= 120 & ~leg;  hi = Lr > 120 & ~leg;
        if strcmp(code,'IS802'), lo = lo & ~red;  hi = hi & ~red; end   % IS 802: redundant members KL/r = L/r
        ec = D.ecc(:);
        KLr(lo & ec == 1) = 30 + 0.75*Lr(lo & ec == 1);
        KLr(lo & ec >= 2) = 60 + 0.50*Lr(lo & ec >= 2);
        KLr(hi & rs == 1) = 28.6 + 0.762*Lr(hi & rs == 1);
        KLr(hi & rs >= 2) = 46.2 + 0.615*Lr(hi & rs >= 2);
        Cc = pi*sqrt(2*E./Fcr);  Fa = pi^2*E./KLr.^2;  el = KLr <= Cc;
        Fa(el) = (1 - 0.5*(KLr(el)./Cc(el)).^2).*Fcr(el);
        Pc = Fa.*Am;
        R.Fcr = Fcr;  R.KLr = KLr;  R.Fa = Fa;
        if strcmp(code,'IS802')
            A1 = t.*(bc - t/2) - d0.*t;  A2 = t.*(bo - t/2);  kk = 3*A1./(3*A1 + A2);
            Pt = fy*(A1 + kk.*A2);
            Pt(leg) = fy*(Am(leg) - 2*d0(leg).*t(leg));
            Pt(~ang) = fy*Am(~ang);
            tau = nan(n,1);  sbb = nan(n,1);
            g = D.grade(:);
            tau(abs(g-4.6) < 1e-6) = 218;  sbb(abs(g-4.6) < 1e-6) = 436;
            tau(abs(g-5.6) < 1e-6) = 310;  sbb(abs(g-5.6) < 1e-6) = 620;
            tau(abs(g-5.8) < 1e-6) = 322;  sbb(abs(g-5.8) < 1e-6) = 620;
            tau(abs(g-8.8) < 1e-6) = 515;  sbb(abs(g-8.8) < 1e-6) = 960;
            o = isnan(tau);  tau(o) = 0.62*fub(o);  sbb(o) = 1.24*fub(o);
            Ab = pi*d.^2/4;  if opt.threads, Ab = boltAs(d); end
            Vs = ns.*tau.*Ab;
            sm = min(2*fy, 1.5*fu);  smp = min(2*fy, 1.5*fup);
            Bb = d.*min([ta*sm, tp.*smp, min(ta,tp).*sbb], [], 2);
            pb = min(Vs, Bb);  Pb = nb.*pb;
            lim = [150 150 250];  if ~isempty(opt.lim), lim = opt.lim; end   % IS 802:2016 cl. 6.3
            slv = KLr;
            tmin = [5 4];  if opt.painted, tmin = [6 5]; end
            ebm = edgeIS(d);  bmin = 2*ebm + t;
        else
            dn = d0 + 1.6;
            Pt = 0.9*fy*(Am - dn.*t);
            Av = t.*(e1 + (nb-1).*p1 - (nb-0.5).*dn);  At = t.*(e2 - 0.5*dn);
            Pt = min(Pt, 0.6*Av*fu + At*fy);
            Pt(leg) = fy*(Am(leg) - 2*dn(leg).*t(leg));
            Pt(~ang) = fy*Am(~ang);
            Ab = pi*d.^2/4;  if opt.threads, Ab = boltAs(d); end
            Fv = ns.*0.62.*fub.*Ab;
            ft = min(fu*ta, fup.*tp);
            Fb = 1.5*d.*ft;  Fe = e1.*ft/1.2;  Fp = (p1 - 0.6*d).*ft/1.2;  Fp(nb < 2) = Inf;
            pb = min([Fv Fb Fe Fp], [], 2);  Pb = nb.*pb;
            lim = [150 200 250];  if ~isempty(opt.lim), lim = opt.lim; end
            slv = KLr;  slv(leg) = Lr(leg);
            tmin = [3 3];
            bmin = 2*0.85*max(1.3*d, t + d/2) + t;
        end
        btmax = 25;
    otherwise   % EN 50341 / EN 1993-3-1
        E = 210000;  gM = opt.gM;  eps = sqrt(235/fy);
        lp1 = (b1 - 2*t)./t/(28.4*eps*sqrt(0.43));  lp2 = (b2 - 2*t)./t/(28.4*eps*sqrt(0.43));
        r1 = ones(n,1);  r2 = ones(n,1);
        q = lp1 > 0.748;  r1(q) = min(1, (lp1(q) - 0.188)./lp1(q).^2);
        q = lp2 > 0.748;  r2(q) = min(1, (lp2(q) - 0.188)./lp2(q).^2);
        r1(~ang) = 1;  r2(~ang) = 1;
        Aeff = Am - (1-r1).*(b1 - 2*t).*t - (1-r2).*(b2 - 2*t).*t;  Aeff(~ang) = Am(~ang);
        lam1 = pi*sqrt(E/fy);  lb = Lr/lam1.*sqrt(Aeff./Am);
        le = 0.35 + 0.7*lb;                                % bracing, v-v axis (Table G.2)
        kl = min(max(0.8 + lb/10, 0.9), 1.0);  le(leg) = kl(leg).*lb(leg);   % legs (Table G.1, symmetric bracing)
        Phi = 0.5*(1 + 0.34*(le - 0.2) + le.^2);
        chi = min(1, 1./(Phi + sqrt(max(Phi.^2 - le.^2, 0))));
        eta = ones(n,1);  eta(nb == 1 & ~leg) = 0.8;
        Pc = eta.*chi.*Aeff*fy/gM(2);
        R.KLr = le;  R.chi = chi;  R.Aeff = Aeff;
        Npl = Am*fy/gM(1);
        An = Am - d0.*t;
        b23 = interpBeta(p1./d0);
        Nu = b23(:,2).*An*fu/gM(3);
        Nu(nb == 2) = b23(nb == 2,1).*An(nb == 2)*fu/gM(3);
        Nu(nb == 1) = 2.0*(e2(nb == 1) - 0.5*d0(nb == 1)).*t(nb == 1)*fu/gM(3);
        Ant = t.*(e2 - 0.5*d0);  Anv = t.*(e1 + (nb-1).*p1 - (nb-0.5).*d0);
        Vb = 0.5*fu*Ant/gM(3) + fy*Anv/(sqrt(3)*gM(1));
        Pt = min([Npl Nu Vb], [], 2);
        Pt(leg) = min(Npl(leg), 0.9*(Am(leg) - 2*d0(leg).*t(leg))*fu/gM(3));
        Pt(~ang) = Npl(~ang);
        if opt.threads
            Ab = boltAs(d);  av = 0.6*ones(n,1);  g = D.grade(:);
            av(abs(g-4.8) < 1e-6 | abs(g-5.8) < 1e-6 | abs(g-6.8) < 1e-6 | abs(g-10.9) < 1e-6) = 0.5;
        else
            Ab = pi*d.^2/4;  av = 0.6*ones(n,1);
        end
        Fv = ns.*av.*fub.*Ab/gM(3);
        k1 = min(2.8*e2./d0 - 1.7, 2.5);  k1 = max(k1, 0);
        fbe = @(fx, tx, ad) k1.*min([ad, fub./fx, ones(n,1)], [], 2).*fx.*d.*tx/gM(3);
        cap15 = @(fx, tx) 1.5*fx.*d.*tx/gM(3);
        ade = e1./(3*d0);  adi = p1./(3*d0) - 0.25;
        Fbe = min([fbe(fu*ones(n,1), ta, ade), fbe(fup, tp, ade), cap15(fu*ones(n,1), ta), cap15(fup, tp)], [], 2);
        Fbi = min([fbe(fu*ones(n,1), ta, adi), fbe(fup, tp, adi), cap15(fu*ones(n,1), ta), cap15(fup, tp)], [], 2);
        Pb = Fbe + max(nb-1, 0).*Fbi;
        sh = Fv < max(Fbe, Fbi);                           % shear weaker than bearing: n times the smallest
        Pb(sh) = nb(sh).*min([Fv(sh) Fbe(sh) Fbi(sh)], [], 2);
        pb = Pb./max(nb,1);
        lim = [120 180 250];  if ~isempty(opt.lim), lim = opt.lim; end
        slv = Lr;
        tmin = [0 0];
        bmin = 2*1.2*d0 + t;
        btmax = Inf;
end
if ~isempty(opt.tmin), tmin = opt.tmin; end
Pb(~D.boltchk) = NaN;  pb(~D.boltchk) = NaN;
% slenderness limit of every member
L = lim(2)*ones(n,1);
L(logical(D.leglim(:))) = lim(1);
if strcmp(code,'ASCE10'), L(:) = lim(2); L(leg) = lim(1); end
if strcmp(code,'EN50341'), L(logical(D.chord(:)) | leg) = lim(1); end
L(red) = lim(3);
uc = Nc./Pc;  ut = Nt./Pt;  ub = Nabs./Pb;  slr = slv./L;
uc(Nc == 0) = 0;  ut(Nt == 0) = 0;  ub(Nabs == 0 & D.boltchk) = 0;
uc(Pc <= 0 & Nc > 0) = Inf;  ut(Pt <= 0 & Nt > 0) = Inf;
tm = tmin(2)*ones(n,1);  tm(logical(D.leglim(:)) | leg) = tmin(1);
fbt = ang & bt > btmax;  fth = ang & t < tm - 1e-9;  fbw = ang & D.boltchk & bc < bmin - 1e-9;
R.Pc = Pc;  R.Pt = Pt;  R.Pb = Pb;  R.pb = pb;  R.uc = uc;  R.ut = ut;  R.ub = ub;  R.slr = slr;  R.slv = slv;  R.lim = L;
R.fbt = fbt;  R.fth = fth;  R.fbw = fbw;  R.flagok = ~(fbt | fth | fbw);  R.bmin = bmin;  R.tmin = tm;
U = [uc ut ub slr];  U(isnan(U)) = 0;
[R.gov, iw] = max(U, [], 2);
nm = {'compression','tension','bolts','slenderness'};
R.govname = nm(iw).';
R.status = repmat({'OK'}, n, 1);
for e = 1:n
    f = {};
    if R.gov(e) > 1 + 1e-9, f{end+1} = nm{iw(e)}; end %#ok<AGROW>
    if fbt(e), f{end+1} = 'w/t > 25'; end %#ok<AGROW>
    if fth(e), f{end+1} = sprintf('t < %g mm', tm(e)); end %#ok<AGROW>
    if fbw(e), f{end+1} = sprintf('leg < %.0f mm for M%g', bmin(e), d(e)); end %#ok<AGROW>
    if ~isempty(f), R.status{e} = ['FAIL: ' strjoin(f, ', ')]; end
end
end

function b = interpBeta(r)                                 % EN 1993-1-8 Table 3.8 (beta2, beta3) for p1/d0 = r
r = min(max(r(:), 2.5), 5);  w = (r - 2.5)/2.5;
b = [0.4 + 0.3*w, 0.5 + 0.2*w];
end

function f = gradeFub(g)
f = floor(g + 1e-9)*100;                                    % property class a.b: fub = 100 a MPa
end

function As = boltAs(d)                                    % tensile stress area, mm^2 (ISO 898, coarse thread)
dd = [12 16 20 22 24 27 30 36];  pp = [1.75 2 2.5 2.5 3 3 3.5 4];
P = interp1(dd, pp, min(max(d,12),36), 'linear');
As = pi/4*(d - 0.9382*P).^2;
end

function e = edgeIS(d)                                     % IS 802 (Part 2) Table 1: edge distance to a rolled edge, mm
dd = [12 16 20];  ee = [16 20 25];
e = interp1(dd, ee, min(max(d,12),20), 'linear');
o = d > 20;  e(o) = 1.25*d(o);                              % beyond the table: 1.25 d (the ratio of the M20 row)
end

function v = r1(x)
if isnan(x), v = '-'; else, v = round(10*x)/10; end
end
function v = r3(x)
if isnan(x), v = '-'; elseif isinf(x), v = Inf; else, v = round(1000*x)/1000; end
end
