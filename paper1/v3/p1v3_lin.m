% Paper 1, v3: linear elastic inputs of the closed-form slip model, from the FE model with rigid joints (same mesh,
% no imperfection) of the study tower and of the IS 802-sized tower, under the study wind (LC2) and gravity.
% Writes out/lin.txt (one line per tower) for p1v3_model.py.
here = fileparts(mfilename('fullpath'));  repo = getenv('REPO');  if isempty(repo), repo = fullfile(here, '..', '..'); end
addpath(fullfile(repo, 'TowerStudio3D'));  if exist('OCTAVE_VERSION','builtin'), addpath(fullfile(repo, 'octave_shims')); end
warning('off','all');
Z = load(fullfile(here, 'out', 'sized.mat'));
fid = fopen(fullfile(here, 'out', 'lin.txt'), 'w');
for t = 1:2
    P = ts_default_spec();
    if t == 2, for fn = {'lev','pan','armsec','cap'}, P.(fn{1}) = Z.Ps.(fn{1}); end, end
    m = ts_build(P);  L = ts_loads(m);
    fe = ts_fe_tower(m, struct('slip','none','imp',0));
    s = 0.01;  so = struct('method','load','lam_max',1,'dlam0',1,'store',false);
    Gw = ts_fe_static(fe, zeros(fe.ndof,1), s*ts_fe_map(fe, m, L.pw), so);
    Gg = ts_fe_static(fe, zeros(fe.ndof,1), ts_fe_map(fe, m, L.pg), so);
    [~,~,~,ow] = ts_fe_asm(fe, Gw.S);  [~,~,~,og] = ts_fe_asm(fe, Gg.S);
    Nwe = ow.N(2,:).'/s;  Nge = og.N(2,:).';                       % element forces -> member pieces (mean of their elements)
    np_ = numel(fe.mem);  Nw = zeros(np_,1);  Ng = Nw;
    for k = 1:np_, Nw(k) = mean(Nwe(fe.mem(k).els));  Ng(k) = mean(Nge(fe.mem(k).els)); end
    ok = fe.orig(:) > 0;
    Nbw = accumarray(fe.orig(ok), Nw(ok), [m.nb 1], @mean);  Nbg = accumarray(fe.orig(ok), Ng(ok), [m.nb 1], @mean);
    Nmx = accumarray(fe.orig(ok), abs(Nw(ok)), [m.nb 1], @max);
    d = m.Xj - m.Xi;  Lb = sqrt(sum(d.^2,2));  xm = 0.5*(m.Xi(:,1) + m.Xj(:,1));  nface = abs(d(:,2)) > abs(d(:,1));
    sel = find(m.grp == 3 & m.pan == 1);  lee = sel(nface(sel) & xm(sel) > 0);  par = sel(~nface(sel));
    th = mean(asind(abs(d(lee,3))./Lb(lee)));
    % most compressed leg element under wind, and its bar
    lg = find(ok & ismember(fe.orig(:), find(m.grp == 1)));  [nwl, k] = min(Nw(lg));  e = lg(k);  bl = fe.orig(e);
    ngl = Ng(e);
    % bolted members: horizontals and diagonals; split shear (parallel-face) diagonals from the rest
    bolted = find(m.isj(:) & ismember(m.grp(:), [2 3]));  shear = bolted(m.grp(bolted) == 3 & ~nface(bolted));
    B = ts_bolt_props(P.bolt.table(3,:), P.bolt);
    Npl = fe.info.area(e)*P.mat.fy;  Lseg = fe.info.L(e);
    fprintf(fid, ['tower %d mass %.1f | diag %s A %.1f mm2 L %.3f m th %.2f | Nlee %.3f kN | leg %s A %.1f mm2 Lseg %.3f m rmin %.2f mm Npl %.1f kN | ' ...
        'nw %.3f kN | Ng %.3f kN | bolt Fs %.3f kN kj %.3e kb %.3e alpha %.3f | maxbolt %.3f kN | maxshear %.3f kN | Vd %.2f kN\n'], ...
        t, sum(m.L0(:).*m.area(:))*P.mat.rho, m.secname{lee(1)}, 1e6*m.area(lee(1)), mean(Lb(lee)), th, mean(Nbw(lee))/1e3, ...
        m.secname{bl}, 1e6*m.area(bl), Lseg, 1e3*ts_section(m.secname{bl}).rv, Npl/1e3, -nwl/1e3, -ngl/1e3, B.Fy/1e3, B.kj, B.kbr, P.bolt.alpha, ...
        max(Nmx(bolted))/1e3, max(Nmx(shear))/1e3, B.Fv/1e3);
end
fclose(fid);  type(fullfile(here, 'out', 'lin.txt'));
