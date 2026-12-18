function varargout = ts_appur(act, varargin)
%TS_APPUR  Appurtenances on a tower: antennas with their mounts, and platforms (table P.appur), and how their loads
%   reach the tower model.
%   P.appur: one row per kind of item, {description, z, n, mass, A, Ca, live}
%     z      height of the load centre (m); above the top level is allowed (dishes on a frame above the top)
%     n      number of items at that height
%     mass   mass of one item with its mount (kg): lumped into the model, so it is in the self-weight case (type self),
%            the gravity state and the modal analysis
%     A      projected area of one item normal to the wind (m^2)
%     Ca     force coefficient on A: wind force of one item q G Ca A along the wind, the same for every wind
%            direction (the azimuth of the items and shielding between them are not modelled)
%     live   live load on one item (kg; platforms: people and tools), load case type live
%   The loads of a row act on the tower axis at height z and go to the four leg corners of the two tower levels
%   around z, a quarter to each corner, split between the two levels in proportion to the distance. Wind forces above
%   the top level (or below the lowest) are split by extrapolation from the two end levels, so that the resultant and
%   its moment about every horizontal axis are those of the force at z; masses and live loads go to the end level.
%   The items act on the axis: no torsion from an eccentric layout. A model without tower levels takes each load at
%   the joint nearest to the point (axis, z).
%   T = ts_appur('table', P)                         the table as an n x 7 cell (empty when P has none)
%   A = ts_appur('num', P)                           its numbers, n x 6 [z n mass A Ca live] (blank / NaN = 0)
%   [nd, w] = ts_appur('spread', X, cornid, axis0, z, extrap)
%                                                    joints and weights (sum 1) of a load at height z on the axis
%                                                    (X joints, cornid level corners of ts_build, extrap as above)
switch lower(act)
    case 'table'
        varargout{1} = getTable(varargin{1});
    case 'num'
        T = getTable(varargin{1});  A = zeros(size(T,1), 6);
        for r = 1:size(T,1)
            for c = 1:6
                x = T{r,c+1};  if ischar(x), x = str2double(x); end
                if isnumeric(x) && ~isempty(x) && isfinite(x(1)), A(r,c) = double(x(1)); end
            end
        end
        varargout{1} = A;
    case 'spread'
        [varargout{1}, varargout{2}] = spread(varargin{:});
    otherwise
        error('ts_appur:act', 'Unknown action "%s" (table, num, spread).', act);
end
end

function T = getTable(P)
T = cell(0,7);
if isstruct(P) && isfield(P,'appur') && iscell(P.appur) && ~isempty(P.appur), T = P.appur; end
if size(T,2) < 7, T(:, end+1:7) = {0}; end
T = T(:, 1:7);
end

function [nd, w] = spread(X, cornid, axis0, z, extrap)
nl = size(cornid, 1);
if nl == 0                                              % no tower levels: the joint nearest to the point
    d = (X(:,1) - axis0(1)).^2 + (X(:,2) - axis0(2)).^2 + (X(:,3) - z).^2;
    [~, nd] = min(d);  w = 1;  return
end
zl = X(cornid(:,1), 3);
if nl == 1, nd = cornid(1,:).';  w = 0.25*ones(4,1);  return; end
i = find(zl <= z, 1, 'last');  if isempty(i), i = 1; end
i = min(i, nl - 1);
t = (z - zl(i))/(zl(i+1) - zl(i));
if ~extrap, t = min(max(t, 0), 1); end
nd = [cornid(i,:) cornid(i+1,:)].';  w = [(1-t)*ones(4,1); t*ones(4,1)]/4;
k = w ~= 0;  nd = nd(k);  w = w(k);
end
