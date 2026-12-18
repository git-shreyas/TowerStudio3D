function B = ts_beam_env(m, U, N)
%TS_BEAM_ENV  Moment envelopes and combined axial + bending utilisation of the beam-columns over the frames U, N.
%   Util_NM = N/Nt (tension) or -N/Nc (compression)  +  My/My,el + Mz/Mz,el   (elastic moments fy*I/c, linear
%   interaction without moment amplification -- indicative). Returns B.My, B.Mz [N m] and B.Unm (nb x 1, NaN for
%   pin-ended bars) and B.Mres (nb x nf resultant end moment, N m) for plotting.
[My, Mz] = ts_moments(m, U);
B.My = max(My,[],2);  B.Mz = max(Mz,[],2);  B.Mres = sqrt(My.^2 + Mz.^2);  B.Unm = nan(m.nb,1);
if isfield(m,'nbeam') && m.nbeam > 0 && ~isempty(N)
    e = m.bm_e;  nf = min(size(N,2), size(U,2));  Ne = N(e,1:nf);
    un = max(Ne,0)./m.Ntc(e) + max(-Ne,0)./m.Ncc(e);
    um = My(e,1:nf)./m.bm_Mcy + Mz(e,1:nf)./m.bm_Mcz;
    B.Unm(e) = max(un + um, [], 2);
end
end
