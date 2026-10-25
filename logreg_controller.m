function rawFile = logreg_controller(cfg)
%LOGREG_CONTROLLER Run every (data set, lambda, solver) case of LOGREG_CONFIG.
%
%   RAWFILE = LOGREG_CONTROLLER(CFG) loads each data set (READ_LIBSVM),
%   appends a column of ones if cfg.addIntercept, builds the problem for
%   every lambda (LOGREG_PROBLEM), and runs every enabled solver from
%   x0 = 0. Results go to <cfg.outputDirectory>/raw_runs.csv with the same
%   columns as the main benchmark (group "logreg", problem = data set,
%   start = "zero"), and the constants of every instance to
%   <cfg.outputDirectory>/instances.csv, including dense_matrix_GiB =
%   8 n^2 / 2^30, the memory of one dense n-by-n matrix (the reason for the
%   dimension cap of gnbfgs).
%
%   Stopping rule: success iff ||F(x_k)|| <= cfg.relativeTolerance *
%   ||F(x_0)||, within the budgets of cfg.protocol. Since x_0 is the same
%   for all solvers, the absolute tolerance is the same for all solvers on
%   an instance; it is logged in the column "tolerance".
%   Timing, failure handling and resume are those of BENCHMARK_CONTROLLER.
%
%   Optional settings (absent in LOGREG_CONFIG, which keeps the behaviour
%   above):
%     cfg.absoluteTolerance  success iff ||F(x_k)|| <= this value (then
%                            cfg.relativeTolerance must be empty or absent)
%     cfg.starts             struct with fields rule = 'zero' (default) or
%                            'uniform', count, scale and seed. 'uniform':
%                            count starts x0 = scale * rand(n, 1) per data
%                            set, drawn in order from
%                            RandStream('mt19937ar', 'Seed', seed + d) for
%                            the d-th data set; the same starts are used for
%                            every lambda and every solver. Case ids get the
%                            suffix _rand01, _rand02, ..., the column start
%                            the value rand01, rand02, ...
%                            Optional field includeZero (default false;
%                            'uniform' only): x0 = 0 is added before the
%                            random starts (suffix _zero, start zero); the
%                            random starts are unchanged.
%     cfg.lambdaPerSample    true: lambda = 1/m (m = number of samples of the
%                            data set; the default C = 1 of LIBLINEAR) is
%                            added after cfg.lambdas, with case ids
%                            LR_<data set>_lambda1overm...; default false.
%                            With true, cfg.lambdas may be empty (1/m only).
%     cfg.datasets(d).labelRule  label rule of READ_LIBSVM ('two-class' if
%                            absent or empty; 'sign' for multi-class files)

validate(cfg);
outDir = cfg.outputDirectory;
if ~exist(outDir, 'dir'), mkdir(outDir); end
histDir = fullfile(outDir, 'histories');
if cfg.saveHistories && ~exist(histDir, 'dir'), mkdir(histDir); end

rawFile = fullfile(outDir, 'raw_runs.csv');
[fid, done, runId] = bm_raw_log('open', rawFile, cfg.resume);
cleanup = onCleanup(@() fclose(fid));
solvers = cfg.solvers([cfg.solvers.enabled]);
if cfg.warmUp
    warm_up(solvers, cfg);
end

starts = start_settings(cfg);
useAbsolute = isfield(cfg, 'absoluteTolerance') && ~isempty(cfg.absoluteTolerance);
instances = {};
for dsIndex = 1:numel(cfg.datasets)
    ds = cfg.datasets(dsIndex);
    labelRule = 'two-class';
    if isfield(ds, 'labelRule') && ~isempty(ds.labelRule), labelRule = ds.labelRule; end
    [A, b, info] = read_libsvm(fullfile(cfg.dataDirectory, ds.file), true, labelRule);
    if cfg.addIntercept
        A = [A, ones(size(A, 1), 1)]; %#ok<AGROW> one extra column
    end
    n = size(A, 2);
    [X0, startNames] = make_starts(starts, n, dsIndex);
    [lambdaValues, lambdaTags, lambdaRules] = lambda_list(cfg, info.m);
    for q = 1:numel(lambdaValues)
        lambda = lambdaValues(q);
        [problem, C] = logreg_problem(A, b, lambda);
        problem.id = dsIndex; problem.name = ds.name; problem.group = 'logreg';
        problem.dimension = n;
        for j = 1:size(X0, 2)
            x0 = X0(:, j);
            caseId = sprintf('LR_%s_%s', ds.name, lambdaTags{q});
            if ~strcmp(starts.rule, 'zero')
                caseId = sprintf('%s_%s', caseId, startNames{j});
            end
            normF0 = norm(problem.F(x0));          % setup only; not counted
            if useAbsolute
                tolerance = cfg.absoluteTolerance;
            else
                tolerance = cfg.relativeTolerance * normF0;
            end
            instances(end+1, :) = {caseId, ds.name, startNames{j}, info.m, n, ...
                C.nnz, lambda, C.c2, C.LUpper, C.c1Upper, C.c1Upper / C.c2, ...
                C.LEstimate, C.ellAdmissible, normF0, tolerance, 8 * n^2 / 2^30, ...
                info.labelMap, lambdaRules{q}}; %#ok<AGROW>

            caseHistory = struct();
            for s = 1:numel(solvers)
                solver = solvers(s);
                if isKey(done, [caseId '|' solver.name]), continue; end
                runId = runId + 1;
                options = bm_merge_structs(cfg.protocol, solver.options);
                options.tolerance = tolerance;
                if ~isempty(solver.instanceOptions)
                    options = bm_merge_structs(options, solver.instanceOptions(C));
                end
                [result, wall, cpu] = bm_timed_call(solver, problem, x0, options, cfg);
                row = {runId, caseId, 'logreg', ds.name, n, startNames{j}, solver.name, ...
                    result.status, double(result.success), result.iterations, ...
                    result.functionEvaluations, result.invalidEvaluations, ...
                    result.restarts, result.finalResidual, wall, cpu, tolerance, ...
                    cfg.protocol.maxIterations, cfg.protocol.maxFunctionEvaluations, ...
                    char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), ...
                    result.message};
                bm_raw_log('write', fid, row);
                if cfg.saveHistories
                    caseHistory.(solver.name) = result.history;
                end
                if cfg.verbose
                    fprintf('%5d  %-32s %-22s %-26s it=%4d fe=%5d relres=%9.2e t=%8.3fs\n', ...
                        runId, caseId, solver.name, result.status, result.iterations, ...
                        result.functionEvaluations, result.finalResidual / normF0, wall);
                end
                clear result
            end
            if cfg.saveHistories && ~isempty(fieldnames(caseHistory))
                bm_save_history(fullfile(histDir, [caseId '.mat']), caseHistory);
            end
        end
        clear problem
    end
    clear A b
end

I = cell2table(instances, 'VariableNames', {'case_id', 'dataset', 'start', 'm', 'n', ...
    'nnz', 'lambda', 'c2', 'L_upper', 'c1_upper', 'kappa_upper', 'L_estimate', ...
    'ell_admissible', 'norm_F0', 'tolerance', 'dense_matrix_GiB', 'label_map', 'lambda_rule'});
writetable(I, fullfile(outDir, 'instances.csv'));
if cfg.verbose
    fprintf('Logistic regression benchmark finished: %d instances.\n', height(I));
end
end

% ======================================================================
function validate(cfg)
required = {'dataDirectory', 'datasets', 'lambdas', 'addIntercept', ...
    'protocol', 'solvers', 'timingRepeats', 'warmUp', ...
    'resume', 'stopOnError', 'saveHistories', 'verbose', 'outputDirectory'};
missing = setdiff(required, fieldnames(cfg));
if ~isempty(missing)
    error('bm:config', 'Configuration is missing field(s): %s.', strjoin(missing, ', '));
end
perSample = isfield(cfg, 'lambdaPerSample') && isequal(cfg.lambdaPerSample, true);
if (isempty(cfg.lambdas) && ~perSample) || any(~(cfg.lambdas > 0 & isfinite(cfg.lambdas)))
    error('bm:config', ['cfg.lambdas must contain positive finite values ', ...
        '(it may be empty only with cfg.lambdaPerSample = true).']);
end
if numel(unique(arrayfun(@(v) sprintf('%.0e', v), cfg.lambdas, 'UniformOutput', false))) ...
        ~= numel(cfg.lambdas)
    error('bm:config', 'cfg.lambdas must differ in the format %%.0e (used in the case ids).');
end
if isfield(cfg, 'lambdaPerSample') && ~(isscalar(cfg.lambdaPerSample) && islogical(cfg.lambdaPerSample))
    error('bm:config', 'cfg.lambdaPerSample must be true or false.');
end
hasRelative = isfield(cfg, 'relativeTolerance') && ~isempty(cfg.relativeTolerance);
hasAbsolute = isfield(cfg, 'absoluteTolerance') && ~isempty(cfg.absoluteTolerance);
if hasRelative == hasAbsolute
    error('bm:config', 'Set exactly one of cfg.relativeTolerance and cfg.absoluteTolerance.');
end
if hasRelative && ~(isscalar(cfg.relativeTolerance) && cfg.relativeTolerance > 0 && ...
        cfg.relativeTolerance < 1)
    error('bm:config', 'cfg.relativeTolerance must lie in (0, 1).');
end
if hasAbsolute && ~(isscalar(cfg.absoluteTolerance) && cfg.absoluteTolerance > 0 && ...
        isfinite(cfg.absoluteTolerance))
    error('bm:config', 'cfg.absoluteTolerance must be a positive finite scalar.');
end
start_settings(cfg);                       % validates cfg.starts
for d = 1:numel(cfg.datasets)
    if isfield(cfg.datasets(d), 'labelRule') && ~isempty(cfg.datasets(d).labelRule) && ...
            ~ismember(cfg.datasets(d).labelRule, {'two-class', 'sign'})
        error('bm:config', 'Data set %s: unknown labelRule ''%s''.', ...
            cfg.datasets(d).name, cfg.datasets(d).labelRule);
    end
end
names = {cfg.solvers.name};
if numel(unique(names)) ~= numel(names) || ~all(cellfun(@isvarname, names))
    error('bm:config', 'Solver names must be unique valid MATLAB identifiers.');
end
protocolFields = fieldnames(bm_common_defaults());
if ~isempty(setxor(fieldnames(cfg.protocol), protocolFields))
    error('bm:config', 'cfg.protocol must have exactly the fields: %s.', ...
        strjoin(protocolFields', ', '));
end
for s = 1:numel(cfg.solvers)
    overlap = intersect(fieldnames(cfg.solvers(s).options), protocolFields);
    if ~isempty(overlap)
        error('bm:config', 'Solver %s overrides protocol option(s) %s.', ...
            cfg.solvers(s).name, strjoin(overlap', ', '));
    end
end
missingFiles = {};
for d = 1:numel(cfg.datasets)
    if ~exist(fullfile(cfg.dataDirectory, cfg.datasets(d).file), 'file')
        missingFiles{end+1} = cfg.datasets(d).file; %#ok<AGROW>
    end
end
if ~isempty(missingFiles)
    error('bm:config', ['Data file(s) not found in %s: %s. Download them from ', ...
        'https://www.csie.ntu.edu.tw/~cjlin/libsvmtools/datasets/binary.html ', ...
        'and decompress the .bz2 files.'], cfg.dataDirectory, strjoin(missingFiles, ', '));
end
end

function starts = start_settings(cfg)
% cfg.starts with defaults; rule 'zero' (one start, x0 = 0) when absent.
starts = struct('rule', 'zero', 'count', 1, 'scale', NaN, 'seed', NaN, 'includeZero', false);
if ~isfield(cfg, 'starts') || isempty(cfg.starts), return; end
names = fieldnames(cfg.starts);
for i = 1:numel(names)
    starts.(names{i}) = cfg.starts.(names{i});
end
if ~(isscalar(starts.includeZero) && islogical(starts.includeZero))
    error('bm:config', 'cfg.starts.includeZero must be true or false.');
end
switch starts.rule
    case 'zero'
        if starts.includeZero
            error('bm:config', 'cfg.starts.includeZero applies to the rule ''uniform'' only.');
        end
        starts.count = 1;
    case 'uniform'
        ok = isscalar(starts.count) && starts.count >= 1 && starts.count == floor(starts.count) && ...
            isscalar(starts.scale) && starts.scale > 0 && isfinite(starts.scale) && ...
            isscalar(starts.seed) && starts.seed >= 0 && starts.seed == floor(starts.seed);
        if ~ok
            error('bm:config', ['cfg.starts (uniform) needs an integer count >= 1, a ', ...
                'positive scale and a nonnegative integer seed.']);
        end
    otherwise
        error('bm:config', 'Unknown cfg.starts.rule ''%s'' (use ''zero'' or ''uniform'').', ...
            starts.rule);
end
end

function [X0, names] = make_starts(starts, n, dsIndex)
% Columns of X0 are the starting points of data set number dsIndex.
if strcmp(starts.rule, 'zero')
    X0 = zeros(n, 1);
    names = {'zero'};
    return;
end
rs = RandStream('mt19937ar', 'Seed', starts.seed + dsIndex);
X0 = starts.scale * rand(rs, n, starts.count);
names = arrayfun(@(j) sprintf('rand%02d', j), 1:starts.count, 'UniformOutput', false);
if starts.includeZero
    X0 = [zeros(n, 1), X0];
    names = [{'zero'}, names];
end
end

function [values, tags, rules] = lambda_list(cfg, m)
% Values of lambda for a data set with m samples, their case-id tags and rules.
values = cfg.lambdas(:)';
tags = arrayfun(@(v) sprintf('lambda%.0e', v), values, 'UniformOutput', false);
rules = repmat({'fixed'}, 1, numel(values));
if isfield(cfg, 'lambdaPerSample') && cfg.lambdaPerSample
    values(end+1) = 1 / m;
    tags{end+1} = 'lambda1overm';
    rules{end+1} = '1/m';
end
end

function warm_up(solvers, cfg)
% One untimed call per solver on a small synthetic instance (first-call
% overheads are excluded from the timings).
rs = RandStream('mt19937ar', 'Seed', 1);
A = sparse(randn(rs, 40, 6) .* (rand(rs, 40, 6) < 0.5));
b = sign(randn(rs, 40, 1)); b(b == 0) = 1;
[problem, C] = logreg_problem(A, b, 1e-2);
x0 = zeros(6, 1);
for s = 1:numel(solvers)
    options = bm_merge_structs(cfg.protocol, solvers(s).options);
    options.tolerance = 1e-6;
    if ~isempty(solvers(s).instanceOptions)
        options = bm_merge_structs(options, solvers(s).instanceOptions(C));
    end
    solvers(s).fun(problem, x0, options);
end
end
