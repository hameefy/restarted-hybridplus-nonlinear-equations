%RUN_LOGREG_SMALL_BENCHMARKS Logistic regression on eleven small LIBSVM data sets.
%
%   Before the first run, place the eleven files listed in LOGREG_SMALL_CONFIG
%   in data/libsvm_small/. Then, with the repository folder as the current
%   folder:
%       run_self_checks                % must print "All self checks passed."
%       run_logreg_small_benchmarks    % -> results_logreg_small/
%
%   Steps
%   1. Check that HYBRIDPLUS_PARAMETERS holds the tuned values
%      (BM_REQUIRE_TUNED_PARAMETERS); load the configuration
%      (logreg_small_config.m) and stop with a list of missing data files.
%   2. Record the environment and every setting (protocol.txt).
%   3. Run all six solvers on every (data set, start) case with three
%      timing repeats (raw_runs.csv, instances.csv, histories/).
%      Interrupted runs resume automatically.
%   4. Tables (GENERATE_LOGREG_TABLES, including logreg_by_dataset), the
%      performance profiles over all cases, and the residual history of
%      the first start of every data set (histories_plots/).
%   The first reading of a data set writes a cache <file>.mat (or
%   <file>.sign.mat) next to it; later runs reuse it.

setup_paths();
bm_require_tuned_parameters();
cfg = logreg_small_config();
fprintf('Output directory: %s\n', cfg.outputDirectory);
fprintf('Enabled solvers: %s\n', strjoin({cfg.solvers([cfg.solvers.enabled]).name}, ', '));
write_protocol(cfg);
rawFile = logreg_controller(cfg);
fprintf('Raw results: %s\n', rawFile);
export_logreg_outputs(cfg);
