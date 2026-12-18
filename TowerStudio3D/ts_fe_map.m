function p = ts_fe_map(fe, m, pm)
%TS_FE_MAP  Load vector of the bar model m (ts_build; joint forces on its DOFs, e.g. from ts_loads, ts_loadcase or
%   a load combination) on the DOFs of the FE model fe (ts_fe_tower, or ts_fe_line for a line model: through
%   fe.bmap). The joints keep their numbers, so the joint forces carry over unchanged (forces on fixed support DOFs are dropped, as in the bar model).
%   pm may have several columns.
if isfield(fe,'bmap'), fn = fe.bmap(1:m.nn);                  % line section (ts_fe_line): bar-model node -> FE joint
elseif isfield(m,'isline') && m.isline, error('ts_fe_map:line','Map the loads of the single tower (m.tower) model.');
else, fn = (1:m.nn).'; end
p = zeros(fe.ndof, size(pm,2));
for q = 1:3
    dm = m.dofmap(1:m.nn,q);  df = fe.dof(fn,q);  ok = dm > 0 & df > 0;
    p(df(ok),:) = p(df(ok),:) + pm(dm(ok),:);
end
if size(pm,1) == m.ndof && any(m.dofq > 3)                 % moments on beam-column rotations, if any
    for q = 4:6
        dm = m.dofmap(1:m.nn,q);  df = fe.dof(fn,q);  ok = dm > 0 & df > 0;
        p(df(ok),:) = p(df(ok),:) + pm(dm(ok),:);
    end
end
end
