function varargout = bm_raw_log(action, varargin)
%BM_RAW_LOG Append-only CSV log of runs, with resume support.
%
%   [FID, DONE, RUNID] = BM_RAW_LOG('open', RAWFILE, RESUME) opens RAWFILE
%   for appending. If it exists and RESUME is true, DONE is a
%   containers.Map whose keys '<case_id>|<solver>' are the runs already
%   logged, and RUNID is the largest run_id so far. If it exists and RESUME
%   is false, an error is raised (results are never overwritten). A new file
%   receives the header BM_RAW_LOG('columns').
%
%   COLUMNS = BM_RAW_LOG('columns') returns the column names.
%   BM_RAW_LOG('write', FID, ROW) appends one row (cell array, one entry per
%   column): text is quoted, integers are printed exactly, other numbers
%   with 16 significant digits.

switch action
    case 'columns'
        varargout{1} = columns();
    case 'open'
        [varargout{1:3}] = open_log(varargin{:});
    case 'write'
        write_row(varargin{:});
    otherwise
        error('bm:internal', 'Unknown bm_raw_log action "%s".', action);
end
end

function c = columns()
c = {'run_id', 'case_id', 'group', 'problem', 'dimension', 'start', ...
    'solver', 'status', 'success', 'iterations', 'function_evaluations', ...
    'invalid_evaluations', 'restarts', 'final_residual', 'elapsed_seconds', ...
    'cpu_seconds', 'tolerance', 'max_iterations', 'max_function_evaluations', ...
    'timestamp', 'message'};
end

function [fid, done, runId] = open_log(rawFile, resume)
done = containers.Map('KeyType', 'char', 'ValueType', 'logical');
runId = 0;
if exist(rawFile, 'file') && resume
    previous = readtable(rawFile, 'TextType', 'string', 'Delimiter', ',');
    for r = 1:height(previous)
        done(char(previous.case_id(r) + "|" + previous.solver(r))) = true;
    end
    if height(previous) > 0, runId = max(previous.run_id); end
    fid = fopen(rawFile, 'a');
elseif exist(rawFile, 'file') && ~resume
    error('bm:outputExists', ['%s already exists and cfg.resume is false. ', ...
        'Move or delete it, or set cfg.resume = true.'], rawFile);
else
    fid = fopen(rawFile, 'w');
    if fid >= 0
        fprintf(fid, '%s\n', strjoin(columns(), ','));
    end
end
if fid < 0
    error('bm:io', 'Cannot open %s for writing.', rawFile);
end
end

function write_row(fid, row)
parts = cell(size(row));
for i = 1:numel(row)
    v = row{i};
    if ischar(v) || isstring(v)
        v = char(v);
        v = strrep(v, '"', '''');
        v = regexprep(v, '[\r\n]+', ' ');
        parts{i} = ['"' v '"'];
    elseif islogical(v)
        parts{i} = sprintf('%d', v);
    elseif isnumeric(v) && isscalar(v) && v == floor(v) && abs(v) < 1e15
        parts{i} = sprintf('%d', v);
    else
        parts{i} = sprintf('%.16g', v);
    end
end
fprintf(fid, '%s\n', strjoin(parts, ','));
end
