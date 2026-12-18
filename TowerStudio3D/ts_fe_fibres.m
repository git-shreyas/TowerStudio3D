function F = ts_fe_fibres(S, nc)
%TS_FE_FIBRES  Fibre layout of a cross-section: F = [x y A] (one row per fibre) about the centroid.
%   S  section struct from ts_section (angle: x along leg 1, y along leg 2), or struct('type','rect','b',b,'h',h)
%      (x across the width b, y across the depth h).
%   nc cells along each angle leg / along the long side of a rectangle (default 6).
%   Every rectangular cell carries 2 x 2 Gauss points, so area, first and second moments of the fibre set equal the
%   exact values of the sharp-cornered section (the same section ts_section measures). Sections given only as an
%   area get a ring of 16 fibres with the same area and radius of gyration.
if nargin < 2, nc = 6; end
if isfield(S,'type') && strcmp(S.type,'rect')
    nx = max(2, round(nc*S.b/max(S.b,S.h)));  ny = max(2, round(nc*S.h/max(S.b,S.h)));
    F = cells(-S.b/2, S.b/2, -S.h/2, S.h/2, nx, ny);
    return
end
if ~S.isangle
    k = (0:15).'*2*pi/16;  rr = sqrt(2)*S.rv;
    F = [rr*cos(k), rr*sin(k), S.A/16*ones(16,1)];
    return
end
b1 = S.b1;  b2 = S.b2;  t = S.t;
F = [cells(0, b1, 0, t, nc, 1); cells(0, t, t, b2, 1, nc)];      % the two legs, as in ts_section
F(:,1) = F(:,1) - S.xg;  F(:,2) = F(:,2) - S.yg;
end

function F = cells(x0, x1, y0, y1, nx, ny)
gx = [-1 1]/(2*sqrt(3));
hx = (x1 - x0)/nx;  hy = (y1 - y0)/ny;
[ix, iy, gi, gj] = ndgrid(1:nx, 1:ny, 1:2, 1:2);
x = x0 + (ix(:) - 0.5)*hx + gx(gi(:)).'*hx;
y = y0 + (iy(:) - 0.5)*hy + gx(gj(:)).'*hy;
F = [x, y, hx*hy/4*ones(numel(x),1)];
end
