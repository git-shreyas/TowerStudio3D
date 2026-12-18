function y = round(x, n)
% Octave test stand-in for MATLAB's round(x, n)
if nargin < 2, y = builtin('round', x); else, y = builtin('round', x*10^n)/10^n; end
end
