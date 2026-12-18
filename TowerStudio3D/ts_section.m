function S = ts_section(spec, rk)
%TS_SECTION  Section properties of a member from its designation.
%   spec  'L100x10'      equal-leg angle, leg 100 mm, thickness 10 mm
%         'L120x80x8'    unequal-leg angle
%         '24' or 24     plain area in cm^2 (no shape: r_min = rk*sqrt(A), no local-buckling check)
%   Angles are treated as sharp-cornered (no root fillet): A = t (b1 + b2 - t). This gives slightly smaller A and
%   r than catalogue values, so it errs on the safe side. Everything is computed here; no table values are used.
%   S fields: name, isangle, A [m^2], rv (minor principal radius) [m], rx, ry (geometric axes) [m],
%             b1, b2, t [m], wt (flat width-thickness ratio of the wider leg, w = b - 2t, i.e. root radius ~ t),
%             xg, yg centroid from the heel; Juu = int x^2 dA, Jvv = int y^2 dA, Juv = int x y dA about the centroid
%             (x along leg 1, y along leg 2) [m^4]; Jt St-Venant torsion constant sum(b t^3)/3 [m^4];
%             pts (6x2) section corners relative to the centroid [m] (for elastic section moduli).
if nargin < 2, rk = 0.5; end
if isstring(spec), spec = char(spec); end
if isnumeric(spec)
    A = double(spec)*1e-4;  S = plain(A, rk, sprintf('%g', spec));  return
end
s = upper(strtrim(spec));
v = str2double(s);
if ~isnan(v), S = plain(v*1e-4, rk, s); return; end
% check the form first, then read the numbers (MATLAB drops a token nested in an optional group, so no tokens here)
if isempty(regexp(s, '^L\s*\d+(\.\d+)?(\s*[X*]\s*\d+(\.\d+)?){1,2}$', 'once'))
    error('ts_section:spec','Section "%s" not understood. Use e.g. L100x10, L120x80x8 or an area in cm^2.', spec);
end
n = str2double(regexp(s, '\d+(\.\d+)?', 'match'));
if numel(n) == 2, b1 = n(1); b2 = n(1); t = n(2); else, b1 = n(1); b2 = n(2); t = n(3); end
if ~(t > 0 && t < min(b1,b2)), error('ts_section:spec','Section "%s": thickness must be smaller than the legs.', spec); end
b1 = b1/1e3;  b2 = b2/1e3;  t = t/1e3;
% two rectangles: leg 1 along local x (0..b1, 0..t); leg 2 along local y (0..t, t..b2)
Ar = [b1*t; t*(b2-t)];  xc = [b1/2; t/2];  yc = [t/2; (b2+t)/2];
Ix0 = [b1*t^3/12; t*(b2-t)^3/12];  Iy0 = [t*b1^3/12; (b2-t)*t^3/12];
A = sum(Ar);  xg = sum(Ar.*xc)/A;  yg = sum(Ar.*yc)/A;
Ixx = sum(Ix0 + Ar.*(yc-yg).^2);  Iyy = sum(Iy0 + Ar.*(xc-xg).^2);  Ixy = sum(Ar.*(xc-xg).*(yc-yg));
Im = (Ixx+Iyy)/2;  Rr = sqrt(((Ixx-Iyy)/2)^2 + Ixy^2);
pts = [0 0; b1 0; b1 t; t t; t b2; 0 b2] - [xg yg];
S = struct('name', sprintf('L%gx%gx%g', 1e3*b1, 1e3*b2, 1e3*t), 'isangle', true, 'A', A, ...
           'rv', sqrt((Im-Rr)/A), 'rx', sqrt(Ixx/A), 'ry', sqrt(Iyy/A), 'b1', b1, 'b2', b2, 't', t, ...
           'wt', (max(b1,b2) - 2*t)/t, 'xg', xg, 'yg', yg, 'Juu', Iyy, 'Jvv', Ixx, 'Juv', Ixy, ...
           'Jt', (b1 + b2 - t)*t^3/3, 'pts', pts);
if b1 == b2, S.name = sprintf('L%gx%g', 1e3*b1, 1e3*t); end
end

function S = plain(A, rk, name)
if ~(A > 0), error('ts_section:spec','Section area must be positive.'); end
r = rk*sqrt(A);  b = sqrt(5*A);  t = A/(2*b);  c = 0.7*b;     % equivalent equal angle for torsion / section modulus
S = struct('name', [name ' cm2'], 'isangle', false, 'A', A, 'rv', r, 'rx', r, 'ry', r, 'b1', NaN, 'b2', NaN, 't', NaN, ...
           'wt', 0, 'xg', NaN, 'yg', NaN, 'Juu', A*r^2, 'Jvv', A*r^2, 'Juv', 0, 'Jt', 2*b*t^3/3, ...
           'pts', [c c; -c c; -c -c; c -c; c c; c c]);
end
