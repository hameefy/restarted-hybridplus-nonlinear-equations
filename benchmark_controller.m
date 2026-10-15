function rawFile = benchmark_controller(cfg)
%BENCHMARK_CONTROLLER Run every (problem, dimension, start, solver) case.
%
%   RAWFILE = BENCHMARK_CONTROLLER(CFG) runs the benchmark defined by CFG
%   (see BENCHMARK_CONFIG or SENSITIVITY_CONFIG) and appends one row per run
%   to <cfg.outputDirectory>/raw_runs.csv, which is returned in RAWFILE. The
%   raw file is the single source for every table and figure.
%
%   Pairing: for each problem and dimension, every enabled solver receives
%   exactly the same initial points (PROBLEM_STARTS with cfg.seed).
%   Timing: wall-clock time of the solver call (tic/toc) and process CPU
%   time (cputime), excluding problem construction and logging; see
%   BM_TIMED_CALL.
%   Failures: an exception thrown by a solver or a problem function is
%   recorded with status 'implementation_error' (and the run continues
%   unless cfg.stopOnError is true). No failed run is ever dropped.
%   Resume: with cfg.resume = true, (case, solver) pairs already present in
%   raw_runs.csv are skipped, so an interrupted suite can be restarted.
%   Progress: with cfg.verbose, one line per run; with the optional field
%   cfg.progressPerCase = true (used by the tuning, with hundreds of
%   solvers per case), one line per case instead.

bm_validate_config(cfg);
outDir = cfg.outputDirectory;
if ~exist(outDir, 'dir'), mkdir(outDir); end
histDir = fullfile(outDir, 'histories');
if cfg.saveHistories && ~exist(histDir, 'dir'), mkdir(histDir); end

rawFile = fullfile(outDir, 'raw_runs.csv');
[fid, done, runId] = bm_raw_log('open', rawFile, cfg.resume);
cleanup = onCleanup(@() fclose(fid));

registry = problem_registry();
solvers = cfg.solvers([cfg.solvers.enabled]);
if cfg.warmUp
    warm_up(solvers, cfg);
end
perCase = isfield(cfg, 'progressPerCase') && cfg.progressPerCase;
perRun = cfg.verbose && ~perCase;

nCases = 0;
for problemId = cfg.problemIds
    entry = registry([registry.id] == problemId);
    for n = cfg.dimensions
        if n < entry.minDimension, continue; end
        starts = problem_starts(n, cfg.seed);
        for startId = cfg.startIds
            if ismember(startId, entry.excludedStarts), continue; end
            start = starts(startId);
            caseId = sprintf('%s_n%d_%s', entry.name, n, start.name);
            problem = struct('id', entry.id, 'name', entry.name, ...
                'group', entry.group, 'dimension', n, 'F', entry.F);
            caseHistory = struct();
            caseTimer = tic;
            nRun = 0;
            for s = 1:numel(solvers)
                solver = solvers(s);
                key = [caseId '|' solver.name];
                if isKey(done, key), continue; end
                runId = runId + 1;
                nRun = nRun + 1;
                options = bm_merge_structs(cfg.protocol, solver.options);
                [result, wall, cpu] = bm_timed_call(solver, problem, start.x0, ...
                    options, cfg);
                row = {runId, caseId, entry.group, entry.name, n, start.name, ...
                    solver.name, result.status, double(result.success), ...
                    result.iterations, result.functionEvaluations, ...
                    result.invalidEvaluations, result.restarts, ...
                    result.finalResidual, wall, cpu, cfg.protocol.tolerance, ...
                    cfg.protocol.maxIterations, cfg.protocol.maxFunctionEvaluations, ...
                    char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), ...
                    result.message};
                bm_raw_log('write', fid, row);
                if cfg.saveHistories
                    caseHistory.(solver.name) = result.history;
                end
                if perRun
                    fprintf('%6d  %-24s %-22s %-34s it=%4d fe=%5d res=%9.2e t=%8.3fs\n', ...
                        runId, caseId, solver.name, result.status, result.iterations, ...
                        result.functionEvaluations, result.finalResidual, wall);
                end
                clear result
            end
            if cfg.saveHistories && ~isempty(fieldnames(caseHistory))
                bm_save_history(fullfile(histDir, [caseId '.mat']), caseHistory);
            end
            nCases = nCases + 1;
            if perCase && nRun > 0
                fprintf('%s  %-24s %4d run(s) in %8.1f s\n', ...
                    char(datetime('now', 'Format', 'HH:mm:ss')), caseId, nRun, toc(caseTimer));
            end
        end
    end
end
if cfg.verbose
    fprintf('Benchmark finished: %d problem-dimension-start cases processed.\n', nCases);
end
end

% ======================================================================
function warm_up(solvers, cfg)
% One untimed call per solver on a small SPD problem, to exclude
% just-in-time compilation and first-call overheads from the timings.
problem = struct('id', 13, 'name', 'P13', 'group', 'spd', 'dimension', 10, ...
    'F', @problem_P13);
x0 = ones(10, 1);
for s = 1:numel(solvers)
    options = bm_merge_structs(cfg.protocol, solvers(s).options);
    solvers(s).fun(problem, x0, options);
end
end
