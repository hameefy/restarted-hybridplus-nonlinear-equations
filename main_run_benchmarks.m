%MAIN_RUN_BENCHMARKS Main driver: full benchmark, then all tables/figures.
%
%   Run from any folder:
%       run('<path>/restarted-hybridplus-nonlinear-equations/main_run_benchmarks.m')
%   or, with the repository folder as the current folder:
%       main_run_benchmarks
%
%   Steps
%   1. Add the framework to the path.
%   2. Check that HYBRIDPLUS_PARAMETERS holds the values selected by
%      RUN_TUNING (BM_REQUIRE_TUNED_PARAMETERS); stop otherwise.
%   3. Load and validate the configuration (benchmark_config.m).
%   4. Record the environment and every setting (protocol.txt).
%   5. Import the runs of the solvers listed in cfg.importRuns (dfsane and
%      dprpplus from results_main/, gnbfgs from results/; BM_IMPORT_RUNS),
%      then run the enabled solvers (restarted_hybridplus,
%      ds_restarted_hybridplus) on all cases
%      (results_main_tuned/raw_runs.csv, histories/*.mat).
%      Interrupted runs resume automatically.
%   6. Build tables, performance profiles and history plots from the raw
%      file only (results_main_tuned/tables, profiles, histories_plots).
%
%   Order of work (see README):
%     run_self_checks, run_tuning, (copy the selection into
%     hybridplus_parameters.m), run_self_checks, main_run_benchmarks,
%     run_logreg_benchmarks, run_sensitivity.
%   To run a subset, edit the configuration after loading it, e.g.
%       cfg.dimensions = [6500 11500];
%       cfg.problemIds = 11:15;

setup_paths();
bm_require_tuned_parameters();
cfg = benchmark_config();
bm_validate_config(cfg);

fprintf('Output directory: %s\n', cfg.outputDirectory);
fprintf('Enabled solvers: %s\n', strjoin({cfg.solvers([cfg.solvers.enabled]).name}, ', '));
write_protocol(cfg);
nImported = bm_import_runs(cfg);
if nImported > 0
    fprintf('Imported %d earlier run(s) of %s (see imported_runs.txt).\n', nImported, ...
        strjoin([cfg.importRuns.solvers], ', '));
end
rawFile = benchmark_controller(cfg);
fprintf('Raw results: %s\n', rawFile);
export_all_outputs(cfg);
