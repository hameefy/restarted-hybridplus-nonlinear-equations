%MAIN_RUN_BENCHMARKS Main driver: full benchmark, then all tables/figures.
%
%   Run from any folder:
%       run('<path>/restarted-hybridplus-nonlinear-equations/main_run_benchmarks.m')
%   or, with the repository folder as the current folder:
%       main_run_benchmarks
%
%   Steps
%   1. Add the framework to the path.
%   2. Load and validate the configuration (benchmark_config.m).
%   3. Record the environment and every setting (results/protocol.txt).
%   4. Import the runs of solvers listed in cfg.importRuns (gnbfgs) from
%      results/ (BM_IMPORT_RUNS), then run all enabled solvers on all cases
%      (results_main/raw_runs.csv, results_main/histories/*.mat).
%      Interrupted runs resume automatically.
%   5. Build tables, performance profiles and history plots from the raw
%      file only (results_main/tables, profiles, histories_plots).
%
%   Order of work:
%     a. run_self_checks          software tests (a few minutes)
%     b. main_run_benchmarks      hybridplus_cr, restarted_hybridplus,
%                                 dfsane, dprpplus (+ imported gnbfgs)
%                                 -> results_main/
%   To run a subset, edit the configuration after loading it, e.g.
%       cfg.dimensions = [6500 11500];
%       cfg.problemIds = 11:15;

setup_paths();
cfg = benchmark_config();
bm_validate_config(cfg);

fprintf('Output directory: %s\n', cfg.outputDirectory);
fprintf('Enabled solvers: %s\n', strjoin({cfg.solvers([cfg.solvers.enabled]).name}, ', '));
write_protocol(cfg);
nImported = bm_import_runs(cfg);
if nImported > 0
    fprintf('Imported %d earlier run(s) of %s (see imported_runs.txt).\n', nImported, ...
        strjoin(cfg.importRuns.solvers, ', '));
end
rawFile = benchmark_controller(cfg);
fprintf('Raw results: %s\n', rawFile);
export_all_outputs(cfg);
