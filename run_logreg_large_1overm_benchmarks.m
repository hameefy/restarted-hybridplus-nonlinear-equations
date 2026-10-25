%RUN_LOGREG_LARGE_1OVERM_BENCHMARKS The five large data sets with lambda = 1/m.
%
%   Uses the data files of LOGREG_CONFIG (data/libsvm/). With the repository
%   folder as the current folder:
%       run_self_checks                     % must print "All self checks passed."
%       run_logreg_large_1overm_benchmarks  % -> results_logreg_large_1overm/
%
%   Steps
%   1. Check the tuned parameters; load LOGREG_LARGE_1OVERM_CONFIG.
%   2. Record the environment and every setting (protocol.txt).
%   3. Run all six solvers from x0 = 0 on every data set with lambda = 1/m,
%      three timing repeats (gnbfgs only for n <= 11500). Interrupted runs
%      resume automatically.
%   4. Tables, profiles and the residual history of every data set.

setup_paths();
bm_require_tuned_parameters();
cfg = logreg_large_1overm_config();
fprintf('Output directory: %s\n', cfg.outputDirectory);
fprintf('Enabled solvers: %s\n', strjoin({cfg.solvers([cfg.solvers.enabled]).name}, ', '));
write_protocol(cfg);
rawFile = logreg_controller(cfg);
fprintf('Raw results: %s\n', rawFile);
export_logreg_outputs(cfg);
