function [My, Mz, Tx] = ts_moments(m, U)
%TS_MOMENTS  End moments of the beam-column bars for displacement frames U (ndof x nf).
%   My, Mz  larger |end moment| about the minor / major principal axis [N m];  Tx  |torque| [N m].
%   nb x nf arrays, NaN for pin-ended bars. Linear recovery with the element matrices of ts_beam_matrix.
nf = size(U,2);  My = nan(m.nb,nf);  Mz = My;  Tx = My;
if ~isfield(m,'nbeam') || m.nbeam == 0, return; end
Uf = [zeros(1,nf); U];
for k = 1:m.nbeam
    fl = m.bm_BT(:,:,k)*Uf(m.bm_dof(k,:)+1,:);          % local end forces [N Vy Vz Mx My Mz] at i and j
    e = m.bm_e(k);
    My(e,:) = max(abs(fl([5 11],:)),[],1);  Mz(e,:) = max(abs(fl([6 12],:)),[],1);  Tx(e,:) = abs(fl(4,:));
end
end
