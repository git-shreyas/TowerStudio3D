function [C,freqs] = ts_rayleigh(K,M,xi,fpair)
%TS_RAYLEIGH  Rayleigh damping C = a0*M + a1*K with ratio xi at two frequencies (default: first two modes of (K,M)).
n = numel(M);  Mi = 1./sqrt(M);
A = full(K).*(Mi*Mi.');  A = 0.5*(A+A.');
w = sqrt(max(sort(real(eig(A))),1e-12));
if nargin > 3 && numel(fpair) == 2, w1 = 2*pi*fpair(1);  w2 = 2*pi*fpair(2); else, w1 = w(1);  w2 = w(2); end
a0 = 2*xi*w1*w2/(w1+w2);  a1 = 2*xi/(w1+w2);
C = a0*spdiags(M,0,n,n) + a1*sparse(K);
freqs = w/(2*pi);
end
