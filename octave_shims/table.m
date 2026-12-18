function T = table(varargin)
% Octave test stand-in: struct of columns
k = find(cellfun(@(x) ischar(x) && strcmp(x,'VariableNames'), varargin), 1);
names = varargin{k+1};  T = struct();
for i = 1:numel(names), T.(names{i}) = varargin{i}; end
end
