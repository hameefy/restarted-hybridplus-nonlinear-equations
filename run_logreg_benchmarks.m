%RUN_LOGREG_BENCHMARKS Logistic regression application: runs, tables, figures.
%
%   Before the first run, place the LIBSVM files listed in LOGREG_CONFIG in
%   data/libsvm/ (decompressed). Then, with the repository folder as the
%   current folder, after RUN_TUNING and after the selection has been copied
%   into HYBRIDPLUS_PARAMETERS:
%       run_self_checks          % must print "All self checks passed."
%       run_logreg_benchmarks    % -> results_logreg_tuned/
%
%   Steps
%   1. Check that HYBRIDPLUS_PARAMETERS holds the tuned values
%      (BM_REQUIRE_TUNED_PARAMETERS); load the configuration
%      (logreg_config.m) and stop with a list of missing data files, if any.
%   2. Record the environment and every setting (protocol.txt).
%   3. Import the runs of dfsane, dprpplus, gnbfgs and lbfgs from
%      results_logreg_timing/ (BM_IMPORT_RUNS), then run
%      restarted_hybridplus and ds_restarted_hybridplus on every
%      (data set, lambda) instance with three timing repeats
%      (raw_runs.csv, instances.csv, histories/). Interrupted runs resume
%      automatically.
%   4. Check that every imported run has the same tolerance as the runs of
%      the same instance made in step 3 (relative tolerance times
%      ||F(x_0)||, recomputed from the data in this session).
%   5. Tables (GENERATE_LOGREG_TABLES), performance profiles over all
%      instances and convergence histories for cfg.analysis.historyCases.
%   The first reading of a data set also writes a cache <file>.mat next to
%   it; later runs reuse it.

setup_paths();
bm_require_tuned_parameters();
cfg = logreg_config();
fprintf('Output directory: %s\n', cfg.outputDirectory);
fprintf('Enabled solvers: %s\n', strjoin({cfg.solvers([cfg.solvers.enabled]).name}, ', '));
write_protocol(cfg);
nImported = bm_import_runs(cfg);
if nImported > 0
    fprintf('Imported %d earlier run(s) of %s (see imported_runs.txt).\n', nImported, ...
        strjoin([cfg.importRuns.solvers], ', '));
end
rawFile = logreg_controller(cfg);
fprintf('Raw results: %s\n', rawFile);

T = load_benchmark_results(rawFile);
imported = startsWith(T.message, "[imported from ");
newRuns = T(~imported, :);
[found, ii] = ismember(T.case_id(imported), newRuns.case_id);
if ~all(found) || any(T.tolerance(imported) ~= newRuns.tolerance(ii(found)))
    error('bm:config', ['Imported runs whose tolerance differs from that of the new ', ...
        'runs of the same instance; the imported runs are not comparable.']);
end
fprintf('Imported runs: tolerances agree with the new runs (%d run(s)).\n', sum(imported));
export_logreg_outputs(cfg);
