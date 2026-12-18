function [R, fe, Rall] = ts_fe_collapse(m, pg, pv, opt, gopt)
%TS_FE_COLLAPSE  Full-tower GMNIA: build the FE model (ts_fe_tower, options opt) and run it to collapse
%   (ts_fe_gmnia, options gopt) under the permanent loads pg and the variable loads pv, both given on the DOFs
%   of the bar model m (ts_loads, ts_loadcase, combinations).
%   1) The perfect model gives the eigenvalue buckling factor lam_cr of pv with pg in place (R.lam_cr, R.B:
%      elastic, linear pre-buckling, perfect geometry).
%   2) Default imperfection (ts_fe_tower): a bow on every member, each in the direction that member bends in a
%      first-order analysis under pg + lam_cr*pv. With opt.impshape = 'mode' the imperfection is the first
%      buckling mode; its sign is arbitrary, so both signs are analysed and the lower collapse load is kept
%      (R, fe); Rall holds both results (R.sign = +1 / -1).
if nargin < 4, opt = struct(); end
if nargin < 5, gopt = struct(); end
if isfield(m,'isline') && m.isline, error('ts_fe_collapse:line','Give the single-tower model (m.tower) and its loads.'); end
o = opt;  t0 = tic;
o0 = o;  o0.imp = 0;  fe0 = ts_fe_tower(m, o0);
B = ts_fe_buckle(fe0, ts_fe_map(fe0, m, pv), 3, ts_fe_map(fe0, m, pg));
hasImp = ~isfield(o,'imp') || o.imp > 0;
isMode = hasImp && isfield(o,'impshape') && strcmp(o.impshape,'mode');
sg = 1;
if isMode
    sg = [1 -1];
    if ~isfield(o,'phi') || isempty(o.phi), o.phi = B.phi(:,1); end
elseif hasImp && (~isfield(o,'pimp') || isempty(o.pimp))
    lr = B.lam(1);  if ~(isfinite(lr) && lr > 0), lr = 1; end
    o.pimp = pg + lr*pv;                                   % bow directions from the bending near the buckling load
end
gopt.buckle = false;
Rall = cell(1, numel(sg));  F = cell(1, numel(sg));  lu = inf(1, numel(sg));
for i = 1:numel(sg)
    o.impsign = sg(i);
    if hasImp, F{i} = ts_fe_tower(m, o); else, F{i} = fe0; end
    Rall{i} = ts_fe_gmnia(F{i}, ts_fe_map(F{i}, m, pg), ts_fe_map(F{i}, m, pv), gopt);
    Rall{i}.sign = sg(i);  Rall{i}.lam_cr = B.lam(1);  Rall{i}.B = B;  lu(i) = Rall{i}.lam_u;
end
[~, k] = min(lu);  R = Rall{k};  fe = F{k};  R.time = toc(t0);
end
