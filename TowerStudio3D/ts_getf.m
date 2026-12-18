function v = ts_getf(o,name,def)
%TS_GETF  Optional struct field with default.
if isstruct(o) && isfield(o,name) && ~isempty(o.(name)), v = o.(name); else, v = def; end
end
