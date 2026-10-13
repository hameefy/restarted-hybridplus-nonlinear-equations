%RUN_LOGREG_BENCHMARKS Logistic regression application: runs, tables, figures.
%
%   Before the first run, place the LIBSVM files listed in LOGREG_CONFIG in
%   data/libsvm/ (decompressed). Then, with the repository folder as the
%   current folder:
%       run_self_checks          % must print "All self checks passed."
%       run_logreg_benchmarks    % -> results_logreg/
%
%   Steps
%   1. Load the configuration (logreg_config.m); stop with a list of
%      missing data files, if any.
%   2. Record the environment and every setting (results_logreg/protocol.txt).
%   3. Run every enabled solver on every (data set, lambda) instance
%      (results_logreg/raw_runs.csv, instances.csv, histories/). Interrupted
%      runs resume automatically.
%   4. Tables (GENERATE_LOGREG_TABLES), performance profiles over all
%      instances and convergence histories for cfg.analysis.historyCases.
%   The first reading of a data set also writes a cache <file>.mat next to
%   it; later runs reuse it.

setup_paths();
cfg = logreg_config();
fprintf('Output directory: %s\n', cfg.outputDirectory);
fprintf('Enabled solvers: %s\n', strjoin({cfg.solvers([cfg.solvers.enabled]).name}, ', '));
write_protocol(cfg);
rawFile = logreg_controller(cfg);
fprintf('Raw results: %s\n', rawFile);
export_logreg_outputs(cfg);
