%RUN_LOGREG_TIMING Logistic regression application rerun with 3 timing repeats.
%
%   Same settings as RUN_LOGREG_BENCHMARKS (LOGREG_CONFIG), except
%       cfg.timingRepeats = 3   (median wall and CPU time of three calls)
%       output directory      results_logreg_timing/
%   so that the single-repeat run in results_logreg/ is kept unchanged.
%   With the repository folder as the current folder:
%       run_self_checks          % must print "All self checks passed."
%       run_logreg_timing        % -> results_logreg_timing/
%   Interrupted runs resume automatically. All solvers are deterministic:
%   at the end, iterations, residual evaluations and status are compared
%   with results_logreg/raw_runs.csv and every difference is listed (there
%   should be none; only the timings may differ).

setup_paths();
cfg = logreg_config();
firstRunDir = cfg.outputDirectory;
cfg.timingRepeats = 3;
cfg.outputDirectory = fullfile(fileparts(firstRunDir), 'results_logreg_timing');
fprintf('Output directory: %s\n', cfg.outputDirectory);
fprintf('Timing repeats: %d\n', cfg.timingRepeats);
fprintf('Enabled solvers: %s\n', strjoin({cfg.solvers([cfg.solvers.enabled]).name}, ', '));
write_protocol(cfg);
rawFile = logreg_controller(cfg);
fprintf('Raw results: %s\n', rawFile);
export_logreg_outputs(cfg);

% Counters must equal those of the first run (deterministic solvers).
firstRawFile = fullfile(firstRunDir, 'raw_runs.csv');
if exist(firstRawFile, 'file')
    T1 = load_benchmark_results(firstRawFile);
    T3 = load_benchmark_results(rawFile);
    nDiff = 0;
    for i = 1:height(T3)
        j = find(T1.case_id == T3.case_id(i) & T1.solver == T3.solver(i), 1);
        if isempty(j)
            fprintf('Not in the first run: %s / %s\n', T3.case_id(i), T3.solver(i));
            nDiff = nDiff + 1;
        elseif T1.iterations(j) ~= T3.iterations(i) || ...
                T1.function_evaluations(j) ~= T3.function_evaluations(i) || ...
                T1.status(j) ~= T3.status(i)
            fprintf('Counters differ: %s / %s\n', T3.case_id(i), T3.solver(i));
            nDiff = nDiff + 1;
        end
    end
    fprintf('Comparison with %s: %d run(s), %d difference(s) in counters or status.\n', ...
        firstRawFile, height(T3), nDiff);
end
