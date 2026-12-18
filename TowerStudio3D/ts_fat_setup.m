function F = ts_fat_setup(m)
%TS_FAT_SETUP  Stress signals for fatigue, recorded during ts_dynamic with  rec = @(u,info) [info.N(F.bars); F.Sm*u].
%   F.bars  tower bars (wires and insulators excluded); their axial stress is N / A (net area for bolted angles).
%   F.Sm    sparse map u -> bending stress at the six section corners of both ends of every beam-column
%           (rows 12(k-1) + [1..6 end i, 7..12 end j]):  sigma = -Mz y / Iz + My z / Iy  in the principal axes
%           (internal moments: -f at end i, +f at end j of the local end forces BT u of ts_beam_matrix).
F.bars = find(~m.iscab);
nbm = m.nbeam;  R = zeros(0,1);  Cc = R;  V = R;
for k = 1:nbm
    B = m.bm_BT(:,:,k);  gi = m.bm_dof(k,:);  fr = find(gi > 0);
    for c = 1:6
        y = m.bm_yc(k,c);  z = m.bm_zc(k,c);
        ri = ( y/m.bm_Iz(k))*B(6,fr) + (-z/m.bm_Iy(k))*B(5,fr);       % end i
        rj = (-y/m.bm_Iz(k))*B(12,fr) + ( z/m.bm_Iy(k))*B(11,fr);     % end j
        R = [R; repmat(12*(k-1)+c, numel(fr), 1); repmat(12*(k-1)+6+c, numel(fr), 1)]; %#ok<AGROW>
        Cc = [Cc; gi(fr).'; gi(fr).']; %#ok<AGROW>
        V = [V; ri.'; rj.']; %#ok<AGROW>
    end
end
F.Sm = sparse(R, Cc, V, 12*nbm, m.ndof);
F.nbm = nbm;
end
