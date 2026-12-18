function [s,info] = ts_excitation(type, t, amp, opt)
%TS_EXCITATION  Deterministic / seeded excitation histories (column vector, same length as t).
%   'seismic'   Kanai-Tajimi filtered noise with Jennings envelope, scaled to peak ground acceleration amp [m/s^2]
%   'gust'      Kaimal-type turbulence, unit-std series n(t) (amp = 1); wind factor (1+TI*n(t))^2 is built by the caller
%   'multisine' rms-normalised multisine 0.5-12 Hz (no RNG), scaled to rms amp
%   opt.seed, opt.wg, opt.zg, opt.V (gust mean speed), opt.L (gust length scale), opt.fmin, opt.fmax
if nargin < 4, opt = struct(); end
t = t(:);  T = t(end);  info = struct();
if ~isfield(opt,'seed'), opt.seed = 1; end
switch type
    case 'seismic'
        wg = getf(opt,'wg',15.0);  zg = getf(opt,'zg',0.6);  K = 120;
        w = linspace(0.5,60,K)*1;  dw = w(2)-w(1);                      % rad/s
        S = (wg^4 + 4*zg^2*wg^2*w.^2)./((wg^2-w.^2).^2 + 4*zg^2*wg^2*w.^2);
        stt = rng;  rng(opt.seed,'twister');  ph = 2*pi*rand(1,K);  rng(stt);
        a = sqrt(2*S*dw);  s = zeros(size(t));
        for k = 1:K, s = s + a(k)*cos(w(k)*t + ph(k)); end
        t1 = 0.15*T;  t2 = 0.55*T;  env = ones(size(t));
        env(t < t1) = (t(t<t1)/t1).^2;  late = t > t2;  env(late) = exp(-0.5*4*(t(late)-t2)/(T-t2));
        s = s.*env;  s = amp*s/max(abs(s));
    case 'gust'
        V = getf(opt,'V',30);  Ls = getf(opt,'L',200);  K = 200;
        f = logspace(log10(0.01),log10(5),K);  df = diff([f(1) f]);  df(1) = f(1);
        S = 4*Ls/V./(1+6*f*Ls/V).^(5/3);
        stt = rng;  rng(opt.seed,'twister');  ph = 2*pi*rand(1,K);  rng(stt);
        a = sqrt(2*S.*df);  s = zeros(size(t));
        for k = 1:K, s = s + a(k)*cos(2*pi*f(k)*t + ph(k)); end
        s = s/std(s);  ramp = min(t/min(2,0.2*T),1);  s = s.*sin(0.5*pi*ramp).^2;
    case 'multisine'
        fmin = getf(opt,'fmin',0.5);  fmax = getf(opt,'fmax',12);  K = 60;  tramp = 0.5;
        k = 1:K;  f = fmin + (fmax-fmin)*(k-0.5)/K;  ph = 2*pi*mod(k*0.6180339887498949 + getf(opt,'off',0), 1.0);
        env = ones(size(t));  m1 = t < tramp;  m2 = t > T-tramp;
        env(m1) = sin(0.5*pi*t(m1)/tramp).^2;  env(m2) = sin(0.5*pi*(T-t(m2))/tramp).^2;
        s = zeros(size(t));
        for kk = 1:K, s = s + cos(2*pi*f(kk)*t + ph(kk)); end
        s = amp*(s.*env)/sqrt(K/2);
    otherwise
        error('ts_excitation:type','unknown excitation type %s',type);
end
s = s(:);
end

function v = getf(o,name,def)
if isfield(o,name) && ~isempty(o.(name)), v = o.(name); else, v = def; end
end
