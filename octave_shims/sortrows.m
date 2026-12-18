function [B, i] = sortrows(A, c, d)
% Octave test stand-in: struct-of-columns tables (sorted by one named column) and numeric matrices
if isstruct(A)
    if ~iscell(c), c = {c}; end
    if nargin < 3, d = repmat({'ascend'},1,numel(c)); elseif ~iscell(d), d = {d}; end
    i = (1:numel(A.(c{1}))).';
    for k = numel(c):-1:1, [~, o] = sort(A.(c{k})(i), d{k});  i = i(o); end
    B = A;  f = fieldnames(A);
    for k = 1:numel(f), B.(f{k}) = A.(f{k})(i); end
    return
end
if nargin < 2, c = 1:size(A,2); end
i = (1:size(A,1)).';
for k = numel(c):-1:1                                  % stable sorts, last key first
    col = abs(c(k));  dirn = 'ascend';  if c(k) < 0, dirn = 'descend'; end
    [~, o] = sort(A(i,col), dirn);  i = i(o);
end
B = A(i,:);
end
