function T = cell2table(C, varargin)
% Octave test stand-in: struct of columns
names = varargin{find(strcmp(varargin,'VariableNames'))+1};
T = struct();
for k = 1:numel(names)
    col = C(:,k);
    if all(cellfun(@(x) isnumeric(x) && isscalar(x), col)), T.(names{k}) = cell2mat(col); else, T.(names{k}) = col; end
end
end
