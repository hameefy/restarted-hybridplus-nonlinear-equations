function [A, b, info] = read_libsvm(file, useCache, labelRule)
%READ_LIBSVM Read a binary-classification data set in LIBSVM text format.
%
%   [A, B, INFO] = READ_LIBSVM(FILE) reads lines of the form
%       <label> <index>:<value> <index>:<value> ...
%   (indices 1-based and increasing) and returns the sparse m-by-d data
%   matrix A (d = largest index), the labels B in {-1, +1} as an m-by-1
%   vector, and INFO with fields file, m, d, nnz and labelMap.
%   Two-class label sets are mapped to {-1, +1}: {-1, +1} unchanged,
%   {0, 1} -> {-1, +1}, {1, 2} -> {-1, +1}; any other label set is an error.
%   [...] = READ_LIBSVM(FILE, true) caches the parsed data in FILE.mat
%   (default) and reuses it while it is newer than FILE; false disables it.
%   [...] = READ_LIBSVM(FILE, USECACHE, 'sign') maps every label by its sign
%   (label < 0 -> -1, label > 0 -> +1), for multi-class files such as
%   svmguide4 (labels -3..3 without 0); a zero label, or a single resulting
%   class, is an error. LABELRULE = 'two-class' (default) is the rule above.
%   The 'sign' rule has its own cache file, FILE.sign.mat.

if nargin < 2 || isempty(useCache), useCache = true; end
if nargin < 3 || isempty(labelRule), labelRule = 'two-class'; end
if ~ismember(labelRule, {'two-class', 'sign'})
    error('bm:io', 'Unknown label rule ''%s'' (use ''two-class'' or ''sign'').', labelRule);
end
if ~exist(file, 'file')
    error('bm:io', 'Data file not found: %s', file);
end
cacheFile = [file '.mat'];
if strcmp(labelRule, 'sign')
    cacheFile = [file '.sign.mat'];
end
if useCache && exist(cacheFile, 'file')
    src = dir(file); cached = dir(cacheFile);
    if cached.datenum >= src.datenum
        S = load(cacheFile, 'A', 'b', 'info');
        A = S.A; b = S.b; info = S.info;
        return;
    end
end

text = fileread(file);
text(text == ':') = ' ';
text(text == sprintf('\r')) = [];
lines = strsplit(text, newline);
lines = lines(~cellfun(@(s) isempty(strtrim(s)) || startsWith(strtrim(s), '#'), lines));
m = numel(lines);
labels = zeros(m, 1);
rowsC = cell(m, 1); colsC = cell(m, 1); valsC = cell(m, 1);
for i = 1:m
    v = sscanf(lines{i}, '%f');
    if isempty(v) || mod(numel(v) - 1, 2) ~= 0
        error('bm:io', '%s: malformed line %d.', file, i);
    end
    labels(i) = v(1);
    idx = v(2:2:end);
    if any(idx < 1 | idx ~= floor(idx))
        error('bm:io', '%s: invalid feature index on line %d.', file, i);
    end
    colsC{i} = idx;
    valsC{i} = v(3:2:end);
    rowsC{i} = i * ones(numel(idx), 1);
end
rows = vertcat(rowsC{:}); cols = vertcat(colsC{:}); vals = vertcat(valsC{:});
d = max([cols; 0]);
A = sparse(rows, cols, vals, m, d);

classes = unique(labels)';
if strcmp(labelRule, 'sign')
    if any(labels == 0) || ~(any(labels < 0) && any(labels > 0))
        error('bm:io', '%s: the sign rule needs nonzero labels of both signs, found %s.', ...
            file, mat2str(classes));
    end
    b = sign(labels);
    map = sprintf('sign: %s -> -1, %s -> +1', mat2str(classes(classes < 0)), ...
        mat2str(classes(classes > 0)));
elseif isequal(classes, [-1 1])
    b = labels; map = '{-1,+1} unchanged';
elseif isequal(classes, [0 1])
    b = 2 * labels - 1; map = '{0,1} -> {-1,+1}';
elseif isequal(classes, [1 2])
    b = 2 * labels - 3; map = '{1,2} -> {-1,+1}';
else
    error('bm:io', '%s: expected two classes, found labels %s.', file, mat2str(classes));
end
info = struct('file', file, 'm', m, 'd', d, 'nnz', nnz(A), 'labelMap', map);
if useCache
    save(cacheFile, 'A', 'b', 'info', '-v7.3');
end
end
