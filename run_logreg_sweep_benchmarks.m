%RUN_LOGREG_SWEEP_BENCHMARKS Sweep of lambda on the eleven small LIBSVM data sets.
%
%   Uses the data files of LOGREG_SMALL_CONFIG (data/libsvm_small/). With the
%   repository folder as the current folder:
%       run_self_checks                % must print "All self checks passed."
%       run_logreg_sweep_benchmarks    % -> results_logreg_sweep/
%
%   Steps
%   1. Check the tuned parameters; load LOGREG_SWEEP_CONFIG.
%   2. Record the environment and every setting (protocol.txt).
%   3. If cfg.reuseRunsFrom is set and the run has not started yet, copy
%      raw_runs.csv and histories/ from that folder (those runs are then
%      skipped by the resume mechanism).
%   4. Run all six solvers on every (data set, lambda, start) case with
%      three timing repeats. Interrupted runs resume automatically.
%   5. Tables, profiles over all cases and the residual histories of x0 = 0.

setup_paths();
bm_require_tuned_parameters();
cfg = logreg_sweep_config();
fprintf('Output directory: %s\n', cfg.outputDirectory);
fprintf('Enabled solvers: %s\n', strjoin({cfg.solvers([cfg.solvers.enabled]).name}, ', '));
write_protocol(cfg);
if bm_reuse_runs(cfg)
    fprintf('Reused the runs of %s\n', cfg.reuseRunsFrom);
end
rawFile = logreg_controller(cfg);
fprintf('Raw results: %s\n', rawFile);
export_logreg_outputs(cfg);
