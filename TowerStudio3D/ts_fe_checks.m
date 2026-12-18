function C = ts_fe_checks(fe, S, opt)
%TS_FE_CHECKS  Member and bolt checks from the forces of the FE tower model (ts_fe_tower) at state S, e.g. the
%   second-order elastic-plastic state under the design loads with member bows (ts_fe_design). Indicative: they
%   follow EN 1993-1-1 / ASCE 10 in style; they are not a design-code verification.
%   1) Cross-section (EN 1993-1-1 6.2.1(7), elastic, and (6.44) for class 4 angles with W_eff = W_el), at the three
%      section points of every element: util_cs = |N| / (A_eff fy/gM0) + max |sigma_M| / (fy/gM0), where sigma_M
%      is the elastic bending stress at the section corners (fibres) from My and Mz about the element axes (any
%      axes: the section stiffness is inverted, product of inertia included). A_eff = A for class 3; class 4
%      (EN 1993-1-1 Table 5.2 for angles: h/t > 15 eps or (b + h)/2t > 11.5 eps) reduces each leg by the
%      outstand factor rho of EN 1993-1-5 4.4 (k_sigma = 0.43, uniform compression, c = leg width).
%      With second-order forces and member bows of the equivalent imperfection (EN 1993-1-1 5.2.2(3)a, Table 5.1:
%      L/250 for angles, buckling curve b, elastic analysis) no separate member buckling check is needed.
%   2) ASCE 10 style axial checks with the FE axial forces (as ts_checks: compression capacity of the bar model
%      with its K factors and angle rules, gross yield and net-section rupture in tension); redundants: own length,
%      K = 1, concentric.
%   3) Bolts (connectors of fe.cn): |N| / min(bolt shear, hole bearing) of the group; slip ratio |N| / slip load;
%      slip [mm].
%   opt.gM0 (1.0). C.members (table per bar-model member and redundant), C.bolts (table per connector), C.max
%   (governing utilisation per check), C.gov (members sorted by governing utilisation).
if nargin < 3, opt = struct(); end
gM0 = ts_getf(opt,'gM0',1.0);
m = fe.m;  I = fe.info;  np = numel(fe.mem);  ne = fe.ne;  el = fe.el;
[~, ~, ~, out] = ts_fe_asm(fe, S);
% ---------------- 1) cross-section checks, per element and section point
yf = el.yf;  zf = el.zf;  af = el.af;
A = sum(af,1);  Sy = sum(af.*yf,1);  Sz = sum(af.*zf,1);
Iyy = sum(af.*yf.^2,1);  Izz = sum(af.*zf.^2,1);  Iyz = sum(af.*yf.*zf,1);
% [N; Mz; My] = E [A -Sy Sz; -Sy Iyy -Iyz; Sz -Iyz Izz] [eps; kz; ky]   (strain e = eps - y kz + z ky)
fy = el.fy;  eps_ = sqrt(235e6./fy);
pc = el.mem(:).';                                           % piece of every element
b1 = I.b1(pc).';  b2 = I.b2(pc).';  tt = I.t(pc).';
isang = isfinite(b1) & isfinite(tt);
cls = 3*ones(1,ne);
r1 = ones(1,ne);  r2 = ones(1,ne);
h = max(b1,b2);  b = min(b1,b2);
c4 = isang & (h./tt > 15*eps_ | (b + h)./(2*tt) > 11.5*eps_);
cls(c4) = 4;
lp1 = (b1./tt)./(28.4*eps_*sqrt(0.43));  lp2 = (b2./tt)./(28.4*eps_*sqrt(0.43));
r1(c4 & lp1 > 0.748) = min(1, (lp1(c4 & lp1 > 0.748) - 0.188)./lp1(c4 & lp1 > 0.748).^2);
r2(c4 & lp2 > 0.748) = min(1, (lp2(c4 & lp2 > 0.748) - 0.188)./lp2(c4 & lp2 > 0.748).^2);
Aeff = A;  Aeff(isang) = A(isang) - (1 - r1(isang)).*b1(isang).*tt(isang) - (1 - r2(isang)).*b2(isang).*tt(isang);
ucs = zeros(3,ne);  Nn = out.N;  Mz = out.Mz;  My = out.My;
for g = 1:3
    % bending stress only (N removed): solve the section for [eps; kz; ky] under [0; Mz; My]
    rhs = [zeros(1,ne); Mz(g,:); My(g,:)];
    K11 = A;  K12 = -Sy;  K13 = Sz;  K22 = Iyy;  K23 = -Iyz;  K33 = Izz;
    x = solve3(K11,K12,K13,K22,K23,K33, rhs);               % = E [eps kz ky]
    sm = x(1,:) - yf.*x(2,:) + zf.*x(3,:);                  % E * strain = stress (nf x ne)
    sm(af == 0) = 0;
    ucs(g,:) = abs(Nn(g,:))./(Aeff.*fy/gM0) + max(abs(sm),[],1)./(fy/gM0);
end
[ue, ge] = max(ucs,[],1);                                   % per element
upc = accumarray(pc(:), ue(:), [np 1], @max);
% governing point of every piece: N, My, Mz there
Ng = zeros(np,1);  Myg = Ng;  Mzg = Ng;  clp = accumarray(pc(:), cls(:), [np 1], @max);
for k = 1:np
    e = fe.mem(k).els;  [~, j] = max(ue(e));  ej = e(j);  gj = ge(ej);
    Ng(k) = Nn(gj,ej);  Myg(k) = My(gj,ej);  Mzg(k) = Mz(gj,ej);
end
% ---------------- 2) ASCE 10 style axial checks with the FE axial forces (mean over the piece)
Npc = accumarray(pc(:), mean(Nn,1).', [np 1])./accumarray(pc(:), 1, [np 1]);
orig = fe.orig(:);  nb = m.nb;  red = find(orig == 0);
Nmax = accumarray(max(orig,1), Npc, [nb 1], @max, -Inf);  Nmin = accumarray(max(orig,1), Npc, [nb 1], @min, Inf);
Nmax(~ismember((1:nb).', orig)) = 0;  Nmin(~ismember((1:nb).', orig)) = 0;
ut = max(Nmax,0)./m.Ntc;  uc = max(-Nmin,0)./m.Ncc;  un = max(Nmax,0)./m.Nu;
ucsm = accumarray(max(orig,1), upc, [nb 1], @max, 0);
% redundants: own length, K = 1, concentric
SR = ts_section(I.opt.redsec);  mat = m.P.mat;
if ~isempty(red)
    Fa = ts_compression(I.L(red), SR.rv*ones(numel(red),1), SR.wt*ones(numel(red),1), false(numel(red),1), ...
                        zeros(numel(red),1), zeros(numel(red),1), mat.fy, mat.E, mat.rule);
    ucr = max(-Npc(red),0)./(Fa*SR.A);  utr = max(Npc(red),0)./(mat.fy*SR.A);
else
    ucr = zeros(0,1);  utr = ucr;
end
% ---------------- 3) bolts (connectors)
B = [];  ubm = nan(nb,1);  srm = nan(nb,1);  slm = nan(nb,1);
if isfield(fe,'cn') && ~isempty(fe.cn)
    lk = out.link;  e = fe.cn.mem(:);  Nc = lk.cN(:);
    ub = abs(Nc)./min(m.Vcap(e), m.Bcap(e));  sr = abs(Nc)./m.Fy(e);  sl = 1e3*abs(lk.cd(:));
    ubm = accumarray(e, ub, [nb 1], @max, NaN);  srm = accumarray(e, sr, [nb 1], @max, NaN);
    slm = accumarray(e, sl, [nb 1], @max, NaN);
    B = table((1:numel(e)).', e, fe.cn.J(:), round(Nc/1e3,2), round(sl,3), round(sr,3), round(ub,3), ...
        'VariableNames', {'Connector','Member','Joint','N_kN','Slip_mm','Slip_ratio','Util_bolt'});
end
% ---------------- tables: bar-model members, then the redundants
gname = {'leg','horizontal','diagonal','plan','arm'};
gb = min(max(m.grp(:),1), numel(gname));
cl = accumarray(max(orig,1), clp, [nb 1], @max, 3);
nr = numel(red);  z = nan(nr,1);
govm = max([ucsm, ut, uc, un, ubm], [], 2);  govr = max([upc(red), ucr, utr], [], 2);
col = {(1:nb + nr).', [gname(gb).'; repmat({'redundant'},nr,1)], [m.secname(:); repmat({SR.name},nr,1)], [cl; clp(red)], ...
       round([m.L0(:); I.L(red)],3), round([Nmax; max(Npc(red),0)]/1e3,2), round([Nmin; min(Npc(red),0)]/1e3,2), ...
       round([ucsm; upc(red)],3), round([uc; ucr],3), round([ut; utr],3), round([un; z],3), round([ubm; z],3), ...
       round([srm; z],3), round([slm; z],3), round([govm; govr],3)};
vn = {'Member','Group','Section','Class','L_m','Nmax_kN','Nmin_kN','Util_section_FE','Util_compression_ASCE10', ...
      'Util_tension','Util_net','Util_bolt','Slip_ratio','Slip_mm','Util_governing'};
[~, o] = sort(col{end}, 'descend');
colo = cellfun(@(c) c(o,:), col, 'UniformOutput', false);
C = struct('members', table(col{:}, 'VariableNames', vn), 'bolts', B, 'gov', table(colo{:}, 'VariableNames', vn), ...
    'order', o, 'pieces', struct('util', upc, 'N', Ng, 'My', Myg, 'Mz', Mzg, 'class', clp, 'Aeff_A', ...
    accumarray(pc(:), (Aeff(:)./A(:)), [np 1], @min)), ...
    'max', struct('section', max([ucsm; upc(red)]), 'compression', max([uc; ucr]), 'tension', max([ut; utr]), ...
                  'net', max(un), 'bolt', mx(ubm), 'slip', mx(srm), 'slip_mm', mx(slm)));
end

function v = mx(x)
x = x(isfinite(x));  if isempty(x), v = NaN; else, v = max(x); end
end

function x = solve3(a11,a12,a13,a22,a23,a33, r)
% solve the symmetric 3 x 3 systems [a11 a12 a13; a12 a22 a23; a13 a23 a33] x = r column by column (vectorised)
c11 = a22.*a33 - a23.^2;  c12 = a13.*a23 - a12.*a33;  c13 = a12.*a23 - a13.*a22;
c22 = a11.*a33 - a13.^2;  c23 = a12.*a13 - a11.*a23;  c33 = a11.*a22 - a12.^2;
dt = a11.*c11 + a12.*c12 + a13.*c13;
x = [c11.*r(1,:) + c12.*r(2,:) + c13.*r(3,:); c12.*r(1,:) + c22.*r(2,:) + c23.*r(3,:); c13.*r(1,:) + c23.*r(2,:) + c33.*r(3,:)]./dt;
end
