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

instances = {};
for dsIndex = 1:numel(cfg.datasets)
    ds = cfg.datasets(dsIndex);
    [A, b, info] = read_libsvm(fullfile(cfg.dataDirectory, ds.file));
    if cfg.addIntercept
        A = [A, ones(size(A, 1), 1)]; %#ok<AGROW> one extra column
    end
    n = size(A, 2);
    for lambda = cfg.lambdas
        [problem, C] = logreg_problem(A, b, lambda);
        caseId = sprintf('LR_%s_lambda%.0e', ds.name, lambda);
        problem.id = dsIndex; problem.name = ds.name; problem.group = 'logreg';
        problem.dimension = n;
        x0 = zeros(n, 1);
        normF0 = norm(problem.F(x0));          % setup only; not counted
        tolerance = cfg.relativeTolerance * normF0;
        instances(end+1, :) = {caseId, ds.name, info.m, n, C.nnz, lambda, ...
            C.c2, C.LUpper, C.c1Upper, C.c1Upper / C.c2, C.LEstimate, ...
            C.ellAdmissible, normF0, tolerance, 8 * n^2 / 2^30}; %#ok<AGROW>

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
            row = {runId, caseId, 'logreg', ds.name, n, 'zero', solver.name, ...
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
                fprintf('%5d  %-26s %-22s %-26s it=%4d fe=%5d relres=%9.2e t=%8.3fs\n', ...
                    runId, caseId, solver.name, result.status, result.iterations, ...
                    result.functionEvaluations, result.finalResidual / normF0, wall);
            end
            clear result
        end
        if cfg.saveHistories && ~isempty(fieldnames(caseHistory))
            bm_save_history(fullfile(histDir, [caseId '.mat']), caseHistory);
        end
        clear problem
    end
    clear A b
end

I = cell2table(instances, 'VariableNames', {'case_id', 'dataset', 'm', 'n', ...
    'nnz', 'lambda', 'c2', 'L_upper', 'c1_upper', 'kappa_upper', 'L_estimate', ...
    'ell_admissible', 'norm_F0', 'tolerance', 'dense_matrix_GiB'});
writetable(I, fullfile(outDir, 'instances.csv'));
if cfg.verbose
    fprintf('Logistic regression benchmark finished: %d instances.\n', height(I));
end
end

% ======================================================================
function validate(cfg)
required = {'dataDirectory', 'datasets', 'lambdas', 'addIntercept', ...
    'relativeTolerance', 'protocol', 'solvers', 'timingRepeats', 'warmUp', ...
    'resume', 'stopOnError', 'saveHistories', 'verbose', 'outputDirectory'};
missing = setdiff(required, fieldnames(cfg));
if ~isempty(missing)
    error('bm:config', 'Configuration is missing field(s): %s.', strjoin(missing, ', '));
end
if isempty(cfg.lambdas) || any(~(cfg.lambdas > 0 & isfinite(cfg.lambdas)))
    error('bm:config', 'cfg.lambdas must contain positive finite values.');
end
if ~(isscalar(cfg.relativeTolerance) && cfg.relativeTolerance > 0 && cfg.relativeTolerance < 1)
    error('bm:config', 'cfg.relativeTolerance must lie in (0, 1).');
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
