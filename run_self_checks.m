function passed = run_self_checks()
%RUN_SELF_CHECKS Correctness checks of the framework (seconds, n <= 20).
%
%   PASSED = RUN_SELF_CHECKS() verifies the problems against independent
%   formulas, the restart logic on an exact scalar example (F = 1.5x, in
%   which w = 0 at k = 1), the evaluation budget, option validation,
%   the performance-profile computation on a hand-computed case, and runs
%   the complete pipeline (controller, tables, profiles, plots) on a tiny
%   configuration in a temporary folder that is deleted afterwards.
%   These are software tests; they produce no benchmark results.

setup_paths();
checks = {
    @check_problems
    @check_scalar_example
    @check_oracle_budget
    @check_option_validation
    @check_solvers_small
    @check_dimension_cap
    @check_initial_step_rules
    @check_dfsane
    @check_profile_computation
    @check_pipeline
    @check_import_runs
    @check_logreg_problem
    @check_lbfgs
    @check_libsvm_reader
    @check_logreg_pipeline
    @check_logreg_small_config
    @check_logreg_random_starts
    @check_logreg_sweep
    @check_logreg_large_1overm
    @check_logreg_curvature
    @check_sensitivity_config
    @check_tuning_config
    @check_tuning_selection
    @check_run_tuning_and_guard
    };
passed = true;
for i = 1:numel(checks)
    name = func2str(checks{i});
    try
        checks{i}();
        fprintf('[PASS] %s\n', name);
    catch err
        passed = false;
        fprintf(2, '[FAIL] %s: %s\n', name, err.message);
    end
end
if passed
    fprintf('All self checks passed.\n');
else
    fprintf(2, 'Some self checks FAILED; do not start the benchmark.\n');
end
end

% ======================================================================
function check_problems()
registry = problem_registry();
n = 7;
x = linspace(0.2, 0.9, n)';
for e = registry
    F = e.F(x);
    assert(isequal(size(F), [n 1]) && all(isfinite(F)) && isreal(F), ...
        '%s does not return a finite real %d-by-1 vector.', e.name, n);
end
e1 = ones(n - 1, 1);
tri = @(a, b, c) diag(b * ones(n, 1)) + diag(a * e1, -1) + diag(c * e1, 1);
% P01
ref = exp(x) + x - 1; ref(1) = exp(x(1)) - 1;
assert(norm(problem_P01(x) - ref) < 1e-14, 'P01 mismatch.');
% P05
h = 1 / (n + 1); S = tri(1, 1, 1) * x;
assert(norm(problem_P05(x) - (x - exp(cos(h * S)))) < 1e-14, 'P05 mismatch.');
% P06 = gradient of Psi(x) = 1/4 sum (x_i^2+x_{i+1}^2)^2 - sum_{i<n} x_i
psi = @(v) 0.25 * sum((v(1:end-1).^2 + v(2:end).^2).^2) - sum(v(1:end-1));
g = zeros(n, 1); step = 1e-6;
for i = 1:n
    ei = zeros(n, 1); ei(i) = step;
    g(i) = (psi(x + ei) - psi(x - ei)) / (2 * step);
end
assert(norm(problem_P06(x) - g) < 1e-7, 'P06 is not the gradient of the Engval function.');
% P07 (componentwise reference)
ref = zeros(n, 1);
ref(1) = 3*x(1)^3 + 2*x(2) - 5 + sin(x(1)-x(2))*sin(x(1)+x(2));
for i = 2:n-1
    ref(i) = -x(i-1)*exp(x(i-1)-x(i)) + x(i)*(4+3*x(i)^2) + 2*x(i+1) ...
        + sin(x(i)-x(i+1))*sin(x(i)+x(i+1)) - 8;
end
ref(n) = -x(n-1)*exp(x(n-1)-x(n)) + 4*x(n) - 3;
assert(norm(problem_P07(x) - ref) < 1e-12, 'P07 mismatch.');
% P09 closed form (see problem_P09.m)
delta = ((1:n)' - 0.5) / n; c = 0.9;
ref = x - 4 / (c * n * (delta' * x) * sum(1 ./ delta));
assert(norm(problem_P09(x) - ref) < 1e-12, 'P09 differs from its documented closed form.');
% P10
ref = (3 - 2 * x) .* x + 1 - tri(1, 0, 2) * x;
assert(norm(problem_P10(x) - ref) < 1e-14, 'P10 mismatch.');
% P11, P13 (matrix references)
assert(norm(problem_P11(x) - (tri(-1, 8, -1) * x + sin(x) - 1)) < 1e-14, 'P11 mismatch.');
assert(norm(problem_P13(x) - (tri(1, 2.5, 1) * x - 1)) < 1e-14, 'P13 mismatch.');
% P14, P15 vanish at r
r = (1:n)' / (n + 1);
assert(norm(problem_P14(r)) < 1e-14 && norm(problem_P15(r)) < 1e-14, ...
    'P14/P15 do not vanish at their known solution.');
% SPD bounds of P11-P15 at a random point
rs = RandStream('mt19937ar', 'Seed', 1);
z = 4 * randn(rs, n, 1);
J11 = tri(-1, 8, -1) + diag(cos(z));
J13 = tri(1, 2.5, 1);
J14 = tri(-1, 4, -1) + diag(cos(z));
J15 = tri(-1, 4, -1) + diag(sech(z).^2);
bounds = {J11, 5, 11; diag(2 - cos(z)), 1, 3; J13, 0.5, 4.5; J14, 1, 7; J15, 2, 7};
for i = 1:size(bounds, 1)
    ev = eig(bounds{i, 1});
    assert(min(ev) >= bounds{i, 2} - 1e-12 && max(ev) <= bounds{i, 3} + 1e-12, ...
        'Spectral bounds of P%d violated.', 10 + i);
end
% start points
st = problem_starts(n, 20260930);
assert(numel(st) == 10 && all(st(9).x0 > 0) && all(st(10).x0 < 0), ...
    'Start points malformed.');
assert(norm(st(6).x0 - (1 - 2 * (1:n)' / (n + 1))) < 1e-15 && ...
    all(abs(st(6).x0) < 1), 'guess6 differs from (n+1-2i)/(n+1) or leaves (-1,1).');
X = [st.x0];
for a = 1:9
    for b = a+1:10
        assert(~isequal(X(:, a), X(:, b)), 'guess%d and guess%d coincide.', a, b);
    end
end
assert(abs(delta' * st(6).x0 + (n - 1) / 6) < 1e-12, ...
    'delta''*guess6 differs from -(n-1)/6 (P9 would be undefined if it were 0).');
end

function check_scalar_example()
% F(x) = 1.5x, x0 = 1, unit initial trial: x1 = -0.5 (negative trial
% accepted); at k = 1, y is parallel to p, so w = 0 and the restart gives
% d1 = -B1 F1 = 0.5 with B1 = 1/1.5, hence x2 = 0 exactly.
problem = struct('F', @(x) 1.5 * x);
opts = struct('tolerance', 0, 'ell', 1, 'u', 1.5, 'rho', 0.5, 'sigma', 0.1, ...
    'tauFcn', @(k) 0.1 * 2.^(-k), 't', 0.5, 'initialStep', 'unit');
res = ds_restarted_hybridplus(problem, 1, opts);
assert(res.success && res.iterations == 2 && res.restarts == 1 && res.x == 0, ...
    'DS restarted hybridplus does not reproduce the scalar example (x1=-0.5, restart, x2=0).');
assert(isequal(res.history.residualNorm, [1.5; 0.75; 0]) && ...
    isequal(res.history.restarted, [false; false; true]), 'Scalar example history mismatch.');
end

function check_oracle_budget()
oracle = ResidualOracle(@(x) x, 2, 2);
oracle.evaluate([1; 2]);
[~, valid] = oracle.evaluate([NaN; 2]);
assert(~valid && oracle.InvalidCount == 1, 'Invalid values not flagged.');
threw = false;
try
    oracle.evaluate([1; 2]);
catch err
    threw = strcmp(err.identifier, 'bm:budgetExhausted');
end
assert(threw && oracle.Count == 2, 'Budget not enforced.');
problem = struct('F', @problem_P05);
names = {'restarted_hybridplus', 'ds_restarted_hybridplus', 'dfsane', 'dprpplus', 'gnbfgs'};
for i = 1:numel(names)
    res = feval(names{i}, problem, 3 * ones(20, 1), struct('maxFunctionEvaluations', 4));
    assert(res.functionEvaluations <= 4, '%s exceeded the evaluation budget.', names{i});
    assert(res.success || strcmp(res.status, 'max_function_evaluations'), ...
        '%s: unexpected status %s under a tiny budget.', names{i}, res.status);
end
end

function check_option_validation()
problem = struct('F', @problem_P13);
threw = false;
try
    restarted_hybridplus(problem, ones(5, 1), struct('sigmaa', 0.1));
catch err
    threw = strcmp(err.identifier, 'bm:invalidOptions');
end
assert(threw, 'A misspelled option was not rejected.');
threw = false;
try
    restarted_hybridplus(problem, ones(5, 1), struct('t', 1));
catch err
    threw = strcmp(err.identifier, 'bm:invalidOptions');
end
assert(threw, 't = 1 was not rejected.');
cfg = benchmark_config();
P = hybridplus_parameters();
for withClipping = [false true]
    name = 'restarted_hybridplus';
    if withClipping, name = 'ds_restarted_hybridplus'; end
    o = cfg.solvers(strcmp({cfg.solvers.name}, name)).options;
    ref = hybridplus_options(P, withClipping);
    fields = fieldnames(ref);
    same = cellfun(@(f) isequal(o.(f), ref.(f)) || (isa(ref.(f), 'function_handle') && ...
        strcmp(func2str(o.(f)), func2str(ref.(f)))), fields);
    assert(all(same) && numel(fieldnames(o)) == numel(fields), ...
        '%s is not configured with HYBRIDPLUS_PARAMETERS.', name);
end
assert(isequal({cfg.solvers.name}, {'restarted_hybridplus', 'ds_restarted_hybridplus', ...
    'dfsane', 'dprpplus', 'gnbfgs'}) && isequal([cfg.solvers.enabled], [true true false false false]), ...
    'Expected restarted_hybridplus (first) and ds_restarted_hybridplus enabled, the others imported.');
root = fileparts(which('benchmark_config'));
assert(numel(cfg.importRuns) == 2 && isequal(cfg.importRuns(1).solvers, {'dfsane', 'dprpplus'}) && ...
    strcmp(cfg.importRuns(1).sourceFile, fullfile(root, 'results_main', 'raw_runs.csv')) && ...
    isequal(cfg.importRuns(2).solvers, {'gnbfgs'}) && ...
    strcmp(cfg.importRuns(2).sourceFile, fullfile(root, 'results', 'raw_runs.csv')), ...
    'Imports are not dfsane/dprpplus from results_main/ and gnbfgs from results/.');
assert(~ismember(cfg.outputDirectory, {fullfile(root, 'results'), fullfile(root, 'results_main')}), ...
    'benchmark_config must not write into the folders of the earlier runs.');
o = cfg.solvers(strcmp({cfg.solvers.name}, 'dfsane')).options;
assert(o.sigmaMin == 1e-10 && o.sigmaMax == 1e10 && o.sigma0 == 1 && o.tauMin == 0.1 && ...
    o.tauMax == 0.5 && o.gamma == 1e-4 && o.M == 10 && o.etaFcn(3, 2) == 2 / 16, ...
    'dfsane is not configured with the values of La Cruz, Martinez and Raydan (2006).');
bm_validate_config(cfg);
bad = cfg; bad.solvers(1).options.tolerance = 1e-3;
threw = false;
try
    bm_validate_config(bad);
catch err
    threw = strcmp(err.identifier, 'bm:config');
end
assert(threw, 'A solver-specific protocol override was not rejected.');
end

function check_solvers_small()
cfg = benchmark_config();
problem = struct('F', @problem_P13);
for s = 1:numel(cfg.solvers)
    opts = cfg.solvers(s).options;
    res = cfg.solvers(s).fun(problem, ones(10, 1), opts);
    validStatus = {'success', 'max_iterations', 'max_function_evaluations', ...
        'line_search_failure', 'numerical_error', 'invalid_trial_point'};
    assert(ismember(res.status, validStatus), '%s returned status %s.', ...
        cfg.solvers(s).name, res.status);
    assert(res.success == (res.finalResidual <= 1e-6), ...
        '%s: success flag inconsistent with the residual test.', cfg.solvers(s).name);
    assert(res.functionEvaluations <= 2000 && res.iterations <= 1000, ...
        '%s violates the protocol limits.', cfg.solvers(s).name);
    fprintf('       %-22s P13 n=10: %-26s it=%d fe=%d res=%.2e\n', ...
        cfg.solvers(s).name, res.status, res.iterations, ...
        res.functionEvaluations, res.finalResidual);
    assert(numel(res.history.residualNorm) == res.iterations + 1, ...
        '%s history length mismatch.', cfg.solvers(s).name);
end
end

function check_dimension_cap()
res = gnbfgs(struct('F', @problem_P13), ones(20, 1), struct('maxDimension', 10));
assert(strcmp(res.status, 'not_run_dimension_cap') && res.functionEvaluations == 0 ...
    && ~res.success, 'gnbfgs dimension cap not honoured.');
end

function check_initial_step_rules()
problem = struct('F', @problem_P13);
x0 = ones(10, 1);
% the defaults must be the benchmark values (HYBRIDPLUS_PARAMETERS)
P = hybridplus_parameters();
for fun = {@restarted_hybridplus, @ds_restarted_hybridplus}
    a = fun{1}(problem, x0, struct());
    b = fun{1}(problem, x0, hybridplus_options(P, true));
    assert(isequal(a.iterations, b.iterations) && isequal(a.functionEvaluations, ...
        b.functionEvaluations) && isequal(a.x, b.x), ...
        '%s: defaults differ from HYBRIDPLUS_PARAMETERS.', func2str(fun{1}));
end

a = restarted_hybridplus(problem, x0, struct('initialStep', 'unit'));
rules = {'unit', 'secant', 'fd'};
for i = 1:numel(rules)
    res = restarted_hybridplus(problem, x0, struct('initialStep', rules{i}));
    assert(res.functionEvaluations <= 2000 && res.iterations <= 1000 && ...
        res.success == (res.finalResidual <= 1e-6), 'Rule %s violates the protocol.', rules{i});
    steps = res.history.stepLength(2:end);
    assert(all(steps > 0 & steps <= 1e6), 'Rule %s: accepted step outside (0, stepMax].', rules{i});
    fprintf('       initialStep=%-7s P13 n=10: %-26s it=%d fe=%d\n', rules{i}, ...
        res.status, res.iterations, res.functionEvaluations);
end
% 'fd' spends one probe per iteration: at least 2 evaluations per iteration
res = restarted_hybridplus(problem, x0, struct('initialStep', 'fd'));
assert(res.functionEvaluations >= 2 * res.iterations + 1, 'Rule fd: probes are not counted.');
% clipping: with stepMin = stepMax = 1 every rule equals 'unit'
c = restarted_hybridplus(problem, x0, struct('initialStep', 'secant', ...
    'stepMin', 1, 'stepMax', 1));
assert(isequal(c.functionEvaluations, a.functionEvaluations) && isequal(c.x, a.x), ...
    'Clipping to [1,1] does not reproduce the unit rule.');
threw = false;
try
    restarted_hybridplus(problem, x0, struct('initialStep', 'bb'));
catch err
    threw = strcmp(err.identifier, 'bm:invalidOptions');
end
assert(threw, 'An unknown initialStep rule was not rejected.');
end

function check_profile_computation()
% Hand-computed example: 3 cases, 2 solvers.
%   case A: s1 = 10, s2 = 20 -> ratios 1, 2
%   case B: s1 fails, s2 = 5 -> Inf, 1
%   case C: both fail         -> Inf, Inf
T = table(["A"; "A"; "B"; "B"; "C"; "C"], ["s1"; "s2"; "s1"; "s2"; "s1"; "s2"], ...
    logical([1; 1; 0; 1; 0; 0]), [10; 20; 3; 5; 7; 7], ...
    'VariableNames', {'case_id', 'solver', 'success', 'iterations'});
p = compute_performance_profile(T, 'iterations', {'s1', 's2'}, 1);
assert(isequal(p.tau, [1; 2]), 'Profile breakpoints wrong.');
assert(isequal(p.rho, [1/3, 1/3; 1/3, 2/3]), 'Profile values wrong.');
assert(isequal(p.solvedFraction, [1/3, 2/3]), 'Solved fractions wrong.');
end

function check_pipeline()
cfg = benchmark_config();
cfg.startIds = [1 8 9];
cfg.importRuns = [];
for s = 1:numel(cfg.solvers), cfg.solvers(s).enabled = true; end   % test every solver
cfg.solvers(strcmp({cfg.solvers.name}, 'gnbfgs')).options.maxDimension = 11;
cfg.dimensions = [10 12];            % gnbfgs runs at n = 10 only
cfg.verbose = false;
cfg.analysis.historyCases = {'P13_n10_guess1'};
cfg.outputDirectory = fullfile(tempdir, sprintf('rhp_selfcheck_%s', ...
    char(datetime('now', 'Format', 'yyyyMMddHHmmssSSS'))));
cleanup = onCleanup(@() rmdir(cfg.outputDirectory, 's'));
write_protocol(cfg);
rawFile = benchmark_controller(cfg);
T = load_benchmark_results(rawFile);
nSolvers = sum([cfg.solvers.enabled]);
expectedCases = 15 * 2 * 3 - 2;     % guess8 excluded for P02 at both n
assert(height(T) == expectedCases * nSolvers, ...
    'Pipeline produced %d rows, expected %d.', height(T), expectedCases * nSolvers);
assert(~any(T.status == "implementation_error"), ...
    'Implementation error in pipeline: %s', strjoin(T.message(T.status == "implementation_error"), ' | '));
% resume must not duplicate rows
benchmark_controller(cfg);
T2 = load_benchmark_results(rawFile);
assert(height(T2) == height(T), 'Resume duplicated runs.');
export_all_outputs(cfg);
required = {fullfile('tables', 'summary_by_solver.csv'), ...
    fullfile('tables', 'summary_by_solver.tex'), fullfile('tables', 'detail_general.tex'), ...
    fullfile('tables', 'detail_spd.tex'), fullfile('tables', 'results_wide.csv'), ...
    fullfile('tables', 'restart_statistics.csv'), fullfile('tables', 'failure_breakdown.csv'), ...
    fullfile('profiles', 'profile_general_iterations.pdf'), ...
    fullfile('profiles', 'profile_spd_elapsed_seconds.csv'), ...
    fullfile('profiles', 'profile_spd_capped_function_evaluations.png'), ...
    fullfile('histories_plots', 'history_P13_n10_guess1.pdf'), 'protocol.txt'};
for i = 1:numel(required)
    assert(exist(fullfile(cfg.outputDirectory, required{i}), 'file') == 2, ...
        'Missing output %s.', required{i});
end
% profiles of a solver subset with legend names in a separate folder
% (MAKE_PAPER_FIGURES): ratios over the subset only, CSV keeps the names
sub = {'restarted_hybridplus', 'dfsane'};
cfg.analysis.profileSolvers = sub;
cfg.analysis.displayNames = struct('restarted_hybridplus', 'restarted hybridplus', 'dfsane', 'DF-SANE');
cfg.analysis.profileDirectory = fullfile(cfg.outputDirectory, 'paper_profiles');
generate_performance_profiles(cfg.outputDirectory, cfg);
C = readtable(fullfile(cfg.analysis.profileDirectory, 'profile_general_function_evaluations.csv'));
assert(isequal(C.Properties.VariableNames, [{'tau'}, sub]), 'Subset profile has other columns.');
G = T(T.group == "general" & ismember(T.solver, sub), :);
p = compute_performance_profile(G, 'function_evaluations', sub, 1);
assert(isequal(size(C{:, 2:end}), size(p.rho)) && max(abs(C{:, 2:end} - p.rho), [], 'all') < 1e-12 && ...
    max(abs(C.tau - p.tau)) < 1e-12 * max(p.tau), 'Subset profile differs from the profile over the subset.');
assert(exist(fullfile(cfg.analysis.profileDirectory, 'profile_spd_elapsed_seconds.pdf'), 'file') == 2, ...
    'Missing subset profile figure.');
cfg.analysis.profileSolvers = {'restarted_hybridplus', 'no_such_solver'};
threw = false;
try
    generate_performance_profiles(cfg.outputDirectory, cfg);
catch err
    threw = strcmp(err.identifier, 'bm:analysis');
end
assert(threw, 'An unknown solver in profileSolvers was accepted.');
end

function check_import_runs()
root = fullfile(tempdir, sprintf('rhp_import_%s', ...
    char(datetime('now', 'Format', 'yyyyMMddHHmmssSSS'))));
cleanup = onCleanup(@() rmdir(root, 's'));
% source: a tiny run of gnbfgs and dprpplus only
src = benchmark_config();
src.dimensions = 10; src.problemIds = [5 13]; src.startIds = [1 2];
for s = 1:numel(src.solvers)
    src.solvers(s).enabled = ismember(src.solvers(s).name, {'gnbfgs', 'dprpplus'});
end
src.verbose = false; src.warmUp = false; src.importRuns = [];
src.outputDirectory = fullfile(root, 'source');
srcRaw = benchmark_controller(src);
% target: import gnbfgs and dprpplus (two import entries), then run
% restarted_hybridplus
cfg = src;
cfg.outputDirectory = fullfile(root, 'target');
cfg.importRuns = struct('solvers', {{'gnbfgs'}, {'dprpplus'}}, 'sourceFile', {srcRaw, srcRaw});
for s = 1:numel(cfg.solvers)
    cfg.solvers(s).enabled = strcmp(cfg.solvers(s).name, 'restarted_hybridplus');
end
bm_validate_config(cfg);
assert(bm_import_runs(cfg) == 8, 'Expected 4 imported gnbfgs and 4 dprpplus runs.');
assert(bm_import_runs(cfg) == 0, 'A second import duplicated runs.');
benchmark_controller(cfg);
T = load_benchmark_results(fullfile(cfg.outputDirectory, 'raw_runs.csv'));
S = load_benchmark_results(srcRaw);
assert(height(T) == 12 && sum(T.solver == "gnbfgs") == 4 && sum(T.solver == "dprpplus") == 4, ...
    'Target does not hold 8 imported runs and 4 new restarted_hybridplus runs.');
both = cfg; both.solvers(strcmp({both.solvers.name}, 'gnbfgs')).enabled = true;
threw = false;
try
    bm_validate_config(both);
catch err
    threw = strcmp(err.identifier, 'bm:config');
end
assert(threw, 'A solver that is both imported and enabled was accepted.');
assert(numel(unique(T.run_id)) == height(T), 'Imported run_ids are not unique.');
G = T(T.solver == "gnbfgs", :); Sg = S(S.solver == "gnbfgs", :);
[~, j] = ismember(G.case_id, Sg.case_id);
assert(isequal(G.iterations, Sg.iterations(j)) && isequal(G.function_evaluations, ...
    Sg.function_evaluations(j)) && isequal(G.status, Sg.status(j)) && ...
    all(startsWith(G.message, "[imported from ")), 'Imported rows differ from the source.');
h = load(fullfile(cfg.outputDirectory, 'histories', 'P13_n10_guess1.mat'), 'caseHistory');
assert(all(isfield(h.caseHistory, {'gnbfgs', 'dprpplus', 'restarted_hybridplus'})), ...
    'Histories of imported and new runs were not merged.');
assert(exist(fullfile(cfg.outputDirectory, 'imported_runs.txt'), 'file') == 2, ...
    'imported_runs.txt not written.');
% a different protocol is refused
bad = cfg; bad.outputDirectory = fullfile(root, 'bad'); bad.protocol.maxIterations = 999;
threw = false;
try
    bm_import_runs(bad);
catch err
    threw = strcmp(err.identifier, 'bm:config');
end
assert(threw, 'Runs with a different protocol were imported.');
end

function check_dfsane()
% (a) F = 2x, x0 = 1: sigma_0 = 1, x1 = 1 - 2 = -1 accepted (f = 4 <= fbar
%     + eta_0 - gamma f = 4 + 2 - 4e-4); then s = -2, y = -4, sigma_1 = 0.5,
%     d = -0.5*(-2) = 1 and x2 = 0 exactly: 2 iterations, 3 evaluations.
res = dfsane(struct('F', @(x) 2 * x), 1, struct('tolerance', 0));
assert(res.success && res.iterations == 2 && res.functionEvaluations == 3 && ...
    res.x == 0, 'dfsane does not reproduce the hand-computed example for F = 2x.');
% (b) safeguard: with sigmaMax = 0.1 the spectral value 0.5 is rejected and,
%     since ||F(x1)|| = 2 > 1, replaced by 1, so x2 = -1 + 2 = 1 (not 0).
res = dfsane(struct('F', @(x) 2 * x), 1, struct('tolerance', 0, 'sigmaMax', 0.1, ...
    'maxIterations', 2));
assert(isequal(res.history.residualNorm, [2; 2; 2]), ...
    'dfsane: out-of-range spectral coefficient not replaced as in the paper.');
% (c) F = -x, x0 = 1: d = -F = 1, x0 + d = 2 is rejected (f = 4 > 1 + 1),
%     x0 - d = 0 is accepted: 1 iteration, 3 evaluations, x = 0.
res = dfsane(struct('F', @(x) -x), 1, struct('tolerance', 0));
assert(res.success && res.iterations == 1 && res.functionEvaluations == 3 && ...
    res.x == 0, 'dfsane: the negative trial direction is not used as in Step 2.');
% (d) invalid trial points are rejected and the parabolic step is safeguarded
res = dfsane(struct('F', @problem_P02), 0.5 * ones(10, 1), struct());
assert(res.functionEvaluations <= 2000 && res.success == (res.finalResidual <= 1e-6), ...
    'dfsane violates the protocol on P02.');
threw = false;
try
    dfsane(struct('F', @problem_P13), ones(5, 1), struct('tauMin', 0.6));
catch err
    threw = strcmp(err.identifier, 'bm:invalidOptions');
end
assert(threw, 'dfsane accepted tauMin >= tauMax.');
end

function [A, b] = synthetic_logreg_data(seed, m, d)
rs = RandStream('mt19937ar', 'Seed', seed);
A = sparse(randn(rs, m, d) .* (rand(rs, m, d) < 0.4));
b = sign(A * randn(rs, d, 1) + 0.3 * randn(rs, m, 1));
b(b == 0) = 1;
end

function check_logreg_problem()
[A, b] = synthetic_logreg_data(7, 50, 5);
A = [A, ones(50, 1)];
lambda = 0.05;
[problem, C] = logreg_problem(A, b, lambda);
rs = RandStream('mt19937ar', 'Seed', 3);
x = randn(rs, 6, 1);
[phi, g] = problem.objective(x);
assert(norm(g - problem.F(x)) == 0, 'objective and F disagree.');
gFd = zeros(6, 1); h = 1e-6;
for i = 1:6
    e = zeros(6, 1); e(i) = h;
    gFd(i) = (problem.objective(x + e) - problem.objective(x - e)) / (2 * h);
end
assert(norm(gFd - g) < 1e-7 * max(1, norm(g)), 'F is not the gradient of phi.');
assert(isfinite(phi), 'phi not finite.');
% exact Jacobian and the bounds c2 I <= J <= c1Upper I
z = b .* (A * x);
s = 1 ./ (1 + exp(z));
J = full(A' * spdiags(s .* (1 - s), 0, 50, 50) * A) / 50 + lambda * eye(6);
Jfd = zeros(6);
for i = 1:6
    e = zeros(6, 1); e(i) = h;
    Jfd(:, i) = (problem.F(x + e) - problem.F(x - e)) / (2 * h);
end
assert(norm(J - Jfd) < 1e-6, 'Jacobian formula of LOGREG_PROBLEM does not match F.');
ev = eig((J + J') / 2);
assert(min(ev) >= C.c2 - 1e-12 && max(ev) <= C.c1Upper + 1e-12, ...
    'Jacobian eigenvalues outside [c2, c1Upper].');
assert(C.LUpper >= norm(full(A))^2 / (4 * 50) - 1e-12, 'LUpper is not an upper bound.');
% admissible clipping: u/ell < 1 + c2/c1 and delta >= c2/2
ell = C.ellAdmissible;
assert(ell < 1 && 1 / ell < 1 + C.c2 / C.c1Upper, 'ellAdmissible violates compatibility.');
assert(C.c2 - C.c1Upper * (1 / ell - 1) >= C.c2 / 2 - 1e-14, 'delta < c2/2.');
% no overflow for large arguments
assert(all(isfinite(problem.F(1e3 * ones(6, 1)))) && ...
    isfinite(problem.objective(-1e3 * ones(6, 1))), 'logistic loss overflows.');
end

function check_lbfgs()
[A, b] = synthetic_logreg_data(11, 60, 8);
[problem, ~] = logreg_problem(A, b, 1e-2);
x0 = zeros(8, 1);
% tolerance 1e-8: below about 1e-9 the decrease of phi (about ||g||^2/(2 lambda))
% is under the rounding level of phi = 0.36, so no value-based line search
% can certify progress (see the note in LBFGS)
res = lbfgs(problem, x0, struct('tolerance', 1e-8));
assert(res.success && res.functionEvaluations <= 2000, ...
    'lbfgs did not solve a small logistic regression problem (%s).', res.status);
assert(norm(problem.F(res.x)) <= 1e-8, 'lbfgs: reported success but ||F|| > tol.');
fprintf('       lbfgs logreg m=60 n=8: it=%d fe=%d res=%.2e\n', res.iterations, ...
    res.functionEvaluations, res.finalResidual);
res = lbfgs(problem, x0, struct('maxFunctionEvaluations', 3, 'tolerance', 1e-12));
assert(strcmp(res.status, 'max_function_evaluations') && res.functionEvaluations <= 3, ...
    'lbfgs exceeded or mis-reported the evaluation budget.');
threw = false;
try
    lbfgs(struct('F', @problem_P13), ones(5, 1), struct());
catch err
    threw = strcmp(err.identifier, 'bm:invalidProblem');
end
assert(threw, 'lbfgs ran without problem.objective.');
% the equation solvers solve the same problem. This checks the interface only,
% so the hybridplus methods run with sigma = 1e-4: the line search accepts
% only lambda*||d_k|| <= ||F_k||*sqrt((1 + eta_k)/(2*sigma)), about 7.1*||F_k||
% for the tuned sigma = 1e-2, which is too short for this problem (Jacobian
% >= lambda*I with lambda = 1e-2) to be solved within the budget.
for name = {'restarted_hybridplus', 'ds_restarted_hybridplus', 'dfsane'}
    opts = struct('tolerance', 1e-8);
    if ~strcmp(name{1}, 'dfsane'), opts.sigma = 1e-4; end
    if strcmp(name{1}, 'ds_restarted_hybridplus'), opts.ell = 0.99; opts.u = 1; end
    r = feval(name{1}, problem, x0, opts);
    assert(r.success, '%s did not solve the small logistic regression problem.', name{1});
end
end

function check_libsvm_reader()
folder = fullfile(tempdir, sprintf('rhp_libsvm_%s', ...
    char(datetime('now', 'Format', 'yyyyMMddHHmmssSSS'))));
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
file = fullfile(folder, 'tiny');
fid = fopen(file, 'w');
fprintf(fid, '1 1:0.5 3:2\n0 2:-1\n\n+1 3:4 4:1e-1\r\n');
fclose(fid);
[A, b, info] = read_libsvm(file);
assert(isequal(full(A), [0.5 0 2 0; 0 -1 0 0; 0 0 4 0.1]) && isequal(b, [1; -1; 1]), ...
    'read_libsvm parsed the test file incorrectly.');
assert(info.m == 3 && info.d == 4 && strcmp(info.labelMap, '{0,1} -> {-1,+1}'), ...
    'read_libsvm info wrong.');
assert(exist([file '.mat'], 'file') == 2, 'read_libsvm did not write its cache.');
[A2, b2] = read_libsvm(file);
assert(isequal(A2, A) && isequal(b2, b), 'read_libsvm cache differs from the parsed data.');
% sign rule for a multi-class file (as svmguide4: labels -3..3 without 0)
multi = fullfile(folder, 'multi');
fid = fopen(multi, 'w');
fprintf(fid, '-3 1:1\n2 2:1\n-1 1:2\n3 2:2\n1 1:3\n-2 2:3\n');
fclose(fid);
threw = false;
try
    read_libsvm(multi, false);
catch err
    threw = strcmp(err.identifier, 'bm:io');
end
assert(threw, 'read_libsvm accepted six classes under the two-class rule.');
[~, b3, info3] = read_libsvm(multi, true, 'sign');
assert(isequal(b3, [-1; 1; -1; 1; 1; -1]) && startsWith(info3.labelMap, 'sign'), ...
    'read_libsvm sign rule maps the labels incorrectly.');
assert(exist([multi '.sign.mat'], 'file') == 2 && exist([multi '.mat'], 'file') ~= 2, ...
    'read_libsvm sign rule does not use its own cache file.');
[~, b4] = read_libsvm(multi, true, 'sign');
assert(isequal(b4, b3), 'read_libsvm sign-rule cache differs from the parsed data.');
end

function write_libsvm(file, A, b)
fid = fopen(file, 'w');
for i = 1:size(A, 1)
    [~, j, v] = find(A(i, :));
    fprintf(fid, '%+d', b(i));
    fprintf(fid, ' %d:%.17g', [j; v]);
    fprintf(fid, '\n');
end
fclose(fid);
end

function check_logreg_pipeline()
folder = fullfile(tempdir, sprintf('rhp_logreg_%s', ...
    char(datetime('now', 'Format', 'yyyyMMddHHmmssSSS'))));
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
[A1, b1] = synthetic_logreg_data(21, 80, 7);
[A2, b2] = synthetic_logreg_data(22, 40, 12);
write_libsvm(fullfile(folder, 'one'), A1, b1);
write_libsvm(fullfile(folder, 'two'), A2, b2);
cfg = logreg_config();
cfg.dataDirectory = folder;
cfg.datasets = struct('name', {'one', 'two'}, 'file', {'one', 'two'}, ...
    'source', {'synthetic', 'synthetic'});
cfg.lambdas = [1e-1, 1e-2];
assert(isequal({cfg.solvers.name}, {'restarted_hybridplus', 'ds_restarted_hybridplus', ...
    'dfsane', 'dprpplus', 'gnbfgs', 'lbfgs'}) && ...
    isequal([cfg.solvers.enabled], [true true false false false false]) && ...
    isequal(cfg.importRuns.solvers, {'dfsane', 'dprpplus', 'gnbfgs', 'lbfgs'}) && ...
    cfg.timingRepeats == 3, ['The logistic regression rerun does not run the two ', ...
    'hybridplus methods with 3 timing repeats and import the other four solvers.']);
% first run: all six solvers (as in results_logreg_timing/)
for s = 1:numel(cfg.solvers), cfg.solvers(s).enabled = true; end
fullCfg = cfg;
cfg.importRuns = [];
cfg.timingRepeats = 1;
cfg.solvers(strcmp({cfg.solvers.name}, 'gnbfgs')).options.maxDimension = 10;  % 'two' (n = 13) is NR
cfg.verbose = false;
cfg.outputDirectory = fullfile(folder, 'out');
cfg.analysis.historyCases = {'LR_one_lambda1e-02'};
write_protocol(cfg);
rawFile = logreg_controller(cfg);
T = load_benchmark_results(rawFile);
nSolvers = sum([cfg.solvers.enabled]);
assert(height(T) == 2 * 2 * nSolvers, 'Logreg pipeline produced %d rows, expected %d.', ...
    height(T), 4 * nSolvers);
assert(~any(T.status == "implementation_error"), 'Implementation error: %s', ...
    strjoin(T.message(T.status == "implementation_error"), ' | '));
I = readtable(fullfile(cfg.outputDirectory, 'instances.csv'), 'TextType', 'string');
[~, ii] = ismember(T.case_id, I.case_id);
assert(all(abs(T.tolerance - 1e-6 * I.norm_F0(ii)) <= 1e-15 * I.norm_F0(ii)), ...
    'Logreg tolerance is not relative to ||F(x0)||.');
assert(all(I.n == [8; 8; 13; 13]), 'Intercept column not added.');
assert(all(abs(I.dense_matrix_GiB - 8 * I.n.^2 / 2^30) < 1e-15), 'dense_matrix_GiB wrong.');
G = T(T.solver == "gnbfgs", :);
assert(all((G.status == "not_run_dimension_cap") == (G.dimension > 10)), ...
    'gnbfgs dimension cap not applied in the logistic regression study.');
logreg_controller(cfg);
assert(height(load_benchmark_results(rawFile)) == height(T), 'Logreg resume duplicated runs.');
export_logreg_outputs(cfg);
required = {'protocol.txt', 'instances.csv', fullfile('tables', 'logreg_instances.tex'), ...
    fullfile('tables', 'logreg_results.tex'), fullfile('tables', 'logreg_summary.csv'), ...
    fullfile('tables', 'logreg_results.csv'), ...
    fullfile('profiles', 'profile_all_function_evaluations.pdf'), ...
    fullfile('profiles', 'profile_logreg_capped_function_evaluations.pdf'), ...
    fullfile('histories_plots', 'history_LR_one_lambda1e-02.pdf')};
for i = 1:numel(required)
    assert(exist(fullfile(cfg.outputDirectory, required{i}), 'file') == 2, ...
        'Missing logreg output %s.', required{i});
end
S = readtable(fullfile(cfg.outputDirectory, 'tables', 'logreg_summary.csv'), 'TextType', 'string');
assert(isequal(unique(S.set)', ["all", "n<=10"]) && ...
    S.attempted(S.set == "all" & S.solver == "gnbfgs") == 2 && ...
    ~S.in_common_set(S.set == "all" & S.solver == "gnbfgs") && ...
    S.attempted(S.set == "n<=10" & S.solver == "gnbfgs") == 2, ...
    'logreg_summary does not separate the capped solver correctly.');
tex = fileread(fullfile(cfg.outputDirectory, 'tables', 'logreg_results.tex'));
assert(contains(tex, ' & NR') && contains(tex, 'dense n-by-n matrix'), ...
    'logreg_results.tex does not document the gnbfgs limitation.');
% second run as configured: import four solvers from the first, run two
cfg2 = fullCfg;
for s = 1:numel(cfg2.solvers)
    cfg2.solvers(s).enabled = ismember(cfg2.solvers(s).name, ...
        {'restarted_hybridplus', 'ds_restarted_hybridplus'});
end
cfg2.importRuns.sourceFile = rawFile;
cfg2.timingRepeats = 1;
cfg2.verbose = false;
cfg2.outputDirectory = fullfile(folder, 'out2');
assert(bm_import_runs(cfg2) == 4 * 4, 'Expected 16 imported logistic regression runs.');
raw2 = logreg_controller(cfg2);
T2 = load_benchmark_results(raw2);
I2 = readtable(fullfile(cfg2.outputDirectory, 'instances.csv'), 'TextType', 'string');
imp = startsWith(T2.message, "[imported from ");
[~, ii] = ismember(T2.case_id(imp), I2.case_id);
assert(height(T2) == 24 && sum(imp) == 16 && ...
    all(abs(T2.tolerance(imp) - I2.tolerance(ii)) <= 1e-14 * I2.tolerance(ii)), ...
    'Imported logistic regression runs are incomplete or have other tolerances.');
newRows = T2(~imp, :);
[~, kk] = ismember(T2.case_id(imp), newRows.case_id);
assert(all(T2.tolerance(imp) == newRows.tolerance(kk)), ...
    'Imported and new runs of an instance have different tolerances.');
new = T2(~imp, :); old = T(ismember(T.solver, ["restarted_hybridplus", "ds_restarted_hybridplus"]), :);
[~, jj] = ismember(new.case_id + "|" + new.solver, old.case_id + "|" + old.solver);
assert(isequal(new.function_evaluations, old.function_evaluations(jj)), ...
    'The rerun of the hybridplus methods is not reproducible.');
end

function check_logreg_small_config()
cfg = logreg_small_config();
large = logreg_config();
names = {cfg.datasets.name};
assert(isequal(names, {'w1a', 'w2a', 'w3a', 'w4a', 'w5a', 'w6a', 'w7a', 'w8a', ...
    'svmguide4', 'phishing', 'fourclass'}), 'The small logistic regression set is not the eleven data sets.');
rules = {cfg.datasets.labelRule};
assert(strcmp(rules{9}, 'sign') && all(strcmp(rules([1:8, 10, 11]), 'two-class')), ...
    'Only svmguide4 must use the sign rule.');
assert(isequal(cfg.lambdas, [0.1, 1e-4]) && ~cfg.addIntercept && isempty(cfg.relativeTolerance) && ...
    cfg.absoluteTolerance == 1e-6 && strcmp(cfg.starts.rule, 'uniform') && ...
    cfg.starts.count == 11 && cfg.starts.scale == 0.5 && cfg.starts.seed == 42, ...
    'Problem, starts or tolerance of the small logistic regression set changed.');
assert(cfg.protocol.maxIterations == large.protocol.maxIterations && ...
    cfg.protocol.maxFunctionEvaluations == large.protocol.maxFunctionEvaluations && ...
    cfg.timingRepeats == 3 && isempty(cfg.importRuns), ...
    'Budgets, timing repeats or imports of the small logistic regression set changed.');
assert(isequal({cfg.solvers.name}, {large.solvers.name}) && all([cfg.solvers.enabled]), ...
    'The small logistic regression set must run all six solvers.');
for s = 1:numel(cfg.solvers)
    a = cfg.solvers(s).options; b = large.solvers(s).options;
    same = isequal(sort(fieldnames(a)), sort(fieldnames(b)));
    for f = fieldnames(a)'
        if ~same, break; end
        if isa(a.(f{1}), 'function_handle')     % separately created handles never compare equal
            same = isa(b.(f{1}), 'function_handle') && strcmp(func2str(a.(f{1})), func2str(b.(f{1})));
        else
            same = isequal(a.(f{1}), b.(f{1}));
        end
    end
    assert(same, 'Solver %s has other options than in LOGREG_CONFIG.', cfg.solvers(s).name);
end
root = fileparts(which('logreg_small_config'));
assert(~ismember(cfg.outputDirectory, {large.outputDirectory, ...
    fullfile(root, 'results_logreg'), fullfile(root, 'results_logreg_timing')}), ...
    'The small logistic regression set would write into another results folder.');
assert(numel(cfg.analysis.historyCases) == 22 && ...
    strcmp(cfg.analysis.historyCases{9}, 'LR_svmguide4_lambda1e-01_rand01') && ...
    strcmp(cfg.analysis.historyCases{20}, 'LR_svmguide4_lambda1e-04_rand01'), ...
    'History plots are not one per data set and eta.');
end

function check_logreg_random_starts()
folder = fullfile(tempdir, sprintf('rhp_logreg_starts_%s', ...
    char(datetime('now', 'Format', 'yyyyMMddHHmmssSSS'))));
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
[A1, b1] = synthetic_logreg_data(31, 70, 6);
[A2, ~] = synthetic_logreg_data(32, 50, 4);
write_libsvm(fullfile(folder, 'one'), A1, b1);
labels2 = repmat([-3; -2; -1; 1; 2; 3], 9, 1); labels2 = labels2(1:50);
write_libsvm(fullfile(folder, 'two'), A2, labels2);      % six classes, sign rule
cfg = logreg_small_config();
cfg.dataDirectory = folder;
cfg.datasets = struct('name', {'one', 'two'}, 'file', {'one', 'two'}, ...
    'source', {'synthetic', 'synthetic'}, 'labelRule', {'two-class', 'sign'});
cfg.starts.count = 2;
cfg.timingRepeats = 1;
cfg.verbose = false;
cfg.outputDirectory = fullfile(folder, 'out');
cfg.analysis.historyCases = {'LR_one_lambda1e-01_rand01', 'LR_two_lambda1e-01_rand01'};
write_protocol(cfg);
rawFile = logreg_controller(cfg);
T = load_benchmark_results(rawFile);
nSolvers = numel(cfg.solvers);
nLambda = numel(cfg.lambdas);                              % 2: both values of eta
assert(height(T) == 2 * nLambda * 2 * nSolvers, ...
    'Random-start pipeline produced %d rows, expected %d.', height(T), 4 * nLambda * nSolvers);
assert(~any(T.status == "implementation_error"), 'Implementation error: %s', ...
    strjoin(T.message(T.status == "implementation_error"), ' | '));
assert(all(T.tolerance == 1e-6), 'The absolute tolerance is not used.');
assert(isequal(sort(unique(T.start))', ["rand01", "rand02"]), 'Start labels wrong.');
I = readtable(fullfile(cfg.outputDirectory, 'instances.csv'), 'TextType', 'string');
assert(all(I.n == [6 * ones(2 * nLambda, 1); 4 * ones(2 * nLambda, 1)]), ...
    'An intercept column was added although addIntercept = false.');
% the starts are 0.5 * rand(n, 2) from RandStream(42 + d), identical for all solvers
data = {A1, b1; A2, sign(labels2)};
for d = 1:2
    rs = RandStream('mt19937ar', 'Seed', 42 + d);
    X0 = 0.5 * rand(rs, size(data{d, 1}, 2), 2);
    problem = logreg_problem(data{d, 1}, data{d, 2}, 0.1);
    for j = 1:2
        caseId = sprintf('LR_%s_lambda1e-01_rand%02d', cfg.datasets(d).name, j);
        normF0 = norm(problem.F(X0(:, j)));
        assert(abs(I.norm_F0(I.case_id == caseId) - normF0) <= 1e-12 * normF0, ...
            'Case %s does not start from the documented random point.', caseId);
        H = load(fullfile(cfg.outputDirectory, 'histories', [caseId '.mat']));
        for s = 1:nSolvers
            h = H.caseHistory.(cfg.solvers(s).name);
            assert(abs(h.residualNorm(1) - normF0) <= 1e-12 * normF0, ...
                '%s did not start case %s from the common point.', cfg.solvers(s).name, caseId);
        end
    end
end
logreg_controller(cfg);
assert(height(load_benchmark_results(rawFile)) == height(T), 'Random-start resume duplicated runs.');
export_logreg_outputs(cfg);
required = {fullfile('tables', 'logreg_by_dataset.csv'), fullfile('tables', 'logreg_by_dataset.tex'), ...
    fullfile('tables', 'logreg_results.tex'), fullfile('tables', 'logreg_instances.tex'), ...
    fullfile('profiles', 'profile_all_function_evaluations.pdf'), ...
    fullfile('histories_plots', 'history_LR_two_lambda1e-01_rand01.pdf')};
for i = 1:numel(required)
    assert(exist(fullfile(cfg.outputDirectory, required{i}), 'file') == 2, ...
        'Missing random-start output %s.', required{i});
end
D = readtable(fullfile(cfg.outputDirectory, 'tables', 'logreg_by_dataset.csv'), 'TextType', 'string');
[~, iiD] = ismember(T.case_id, I.case_id);
lambdaOfRun = I.lambda(iiD);
assert(height(D) == 2 * nLambda * nSolvers && all(D.starts == 2) && ...
    all(D.solved == arrayfun(@(i) sum(T.success(T.problem == D.dataset(i) & ...
    T.solver == D.solver(i) & lambdaOfRun == D.lambda(i))), (1:height(D))')), ...
    'logreg_by_dataset counts are wrong.');
tex = fileread(fullfile(cfg.outputDirectory, 'tables', 'logreg_instances.tex'));
assert(numel(strfind(tex, '\\')) == 1 + 2 * nLambda, ...   % header + one row per (data set, eta)
    'logreg_instances.tex does not list each (data set, eta) once.');
% a rerun in a fresh folder reproduces the counters
cfg.outputDirectory = fullfile(folder, 'out2');
T2 = load_benchmark_results(logreg_controller(cfg));
[~, jj] = ismember(T2.case_id + "|" + T2.solver, T.case_id + "|" + T.solver);
assert(isequal(T2.function_evaluations, T.function_evaluations(jj)) && ...
    isequal(T2.iterations, T.iterations(jj)), 'The random-start runs are not reproducible.');
end

function check_logreg_sweep()
% Configuration of the lambda sweep
cfg = logreg_sweep_config();
small = logreg_small_config();
assert(isequal(cfg.lambdas, [1e-1, 1e-2, 1e-3, 1e-4]) && cfg.lambdaPerSample && ...
    cfg.starts.includeZero && cfg.starts.count == 11 && cfg.starts.scale == 0.5 && ...
    cfg.starts.seed == 42 && strcmp(cfg.starts.rule, 'uniform') && isempty(cfg.reuseRunsFrom), ...
    'Lambdas, starts or reuse of the lambda sweep changed.');
assert(isequal({cfg.datasets.name}, {small.datasets.name}) && ...
    isequaln(cfg.protocol, small.protocol) && cfg.absoluteTolerance == small.absoluteTolerance && ...
    isequal({cfg.solvers.name}, {small.solvers.name}) && cfg.timingRepeats == 3 && ~cfg.addIntercept, ...
    'The sweep must use the data sets, protocol and solvers of the small set.');
assert(~strcmp(cfg.outputDirectory, small.outputDirectory), ...
    'The sweep would write into results_logreg_small.');
assert(numel(cfg.analysis.historyCases) == 55 && ...
    strcmp(cfg.analysis.historyCases{1}, 'LR_w1a_lambda1e-01_zero') && ...
    strcmp(cfg.analysis.historyCases{55}, 'LR_fourclass_lambda1overm_zero'), ...
    'History plots are not one per data set and lambda (start x0 = 0).');

% Pipeline on two synthetic data sets: x0 = 0 added, lambda = 1/m added, reuse
folder = fullfile(tempdir, sprintf('rhp_logreg_sweep_%s', ...
    char(datetime('now', 'Format', 'yyyyMMddHHmmssSSS'))));
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
[A1, b1] = synthetic_logreg_data(31, 70, 6);
[A2, ~] = synthetic_logreg_data(32, 50, 4);
write_libsvm(fullfile(folder, 'one'), A1, b1);
labels2 = repmat([-3; -2; -1; 1; 2; 3], 9, 1); labels2 = labels2(1:50);
write_libsvm(fullfile(folder, 'two'), A2, labels2);
cfg.dataDirectory = folder;
cfg.datasets = struct('name', {'one', 'two'}, 'file', {'one', 'two'}, ...
    'source', {'synthetic', 'synthetic'}, 'labelRule', {'two-class', 'sign'});
cfg.lambdas = 0.1;
cfg.starts.count = 2;
cfg.timingRepeats = 1;
cfg.verbose = false;
cfg.analysis.historyCases = {'LR_one_lambda1overm_zero'};
nSolvers = numel(cfg.solvers);

src = cfg;                                   % earlier run: random starts, fixed lambda only
src.lambdaPerSample = false;
src.starts.includeZero = false;
src.outputDirectory = fullfile(folder, 'src');
S = load_benchmark_results(logreg_controller(src));

cfg.reuseRunsFrom = src.outputDirectory;
cfg.outputDirectory = fullfile(folder, 'out');
write_protocol(cfg);
assert(bm_reuse_runs(cfg), 'The earlier runs were not copied.');
assert(~bm_reuse_runs(cfg), 'Runs were copied into a run that has already started.');
T = load_benchmark_results(logreg_controller(cfg));
assert(height(T) == 2 * 2 * 3 * nSolvers, 'Sweep pipeline produced %d rows, expected %d.', ...
    height(T), 12 * nSolvers);
assert(~any(T.status == "implementation_error"), 'Implementation error: %s', ...
    strjoin(T.message(T.status == "implementation_error"), ' | '));
assert(isequal(sort(unique(T.start))', ["rand01", "rand02", "zero"]), 'Start labels wrong.');
[isOld, kk] = ismember(T.case_id + "|" + T.solver, S.case_id + "|" + S.solver);
assert(sum(isOld) == height(S) && isequal(T.timestamp(isOld), S.timestamp(kk(isOld))) && ...
    isequal(T.run_id(isOld), S.run_id(kk(isOld))), 'Reused runs were rerun or altered.');
I = readtable(fullfile(cfg.outputDirectory, 'instances.csv'), 'TextType', 'string');
Isrc = readtable(fullfile(src.outputDirectory, 'instances.csv'), 'TextType', 'string');
m = [70, 50];
data = {A1, b1; A2, sign(labels2)};
for d = 1:2
    rows = I.dataset == cfg.datasets(d).name & I.lambda_rule == "1/m";
    assert(sum(rows) == 3 && all(abs(I.lambda(rows) - 1 / m(d)) <= 1e-15) && ...
        all(startsWith(I.case_id(rows), sprintf('LR_%s_lambda1overm_', cfg.datasets(d).name))), ...
        'Data set %s: lambda = 1/m is not used as documented.', cfg.datasets(d).name);
    for lambda = [0.1, 1 / m(d)]
        problem = logreg_problem(data{d, 1}, data{d, 2}, lambda);
        normF0 = norm(problem.F(zeros(size(data{d, 1}, 2), 1)));
        r = I.dataset == cfg.datasets(d).name & abs(I.lambda - lambda) <= 1e-15 & I.start == "zero";
        assert(sum(r) == 1 && abs(I.norm_F0(r) - normF0) <= 1e-12 * normF0, ...
            'Data set %s: the start zero is not x0 = 0.', cfg.datasets(d).name);
    end
end
[isRand, jj] = ismember(Isrc.case_id, I.case_id);
assert(all(isRand) && isequal(I.norm_F0(jj), Isrc.norm_F0), ...
    'Adding x0 = 0 changed the random starts.');
H = load(fullfile(cfg.outputDirectory, 'histories', 'LR_one_lambda1overm_zero.mat'));
assert(all(cellfun(@(s) isfield(H.caseHistory, s), {cfg.solvers.name})), ...
    'The history of a new case is incomplete.');
% a fresh run without reuse gives the same counters
fresh = cfg;
fresh.reuseRunsFrom = '';
fresh.outputDirectory = fullfile(folder, 'fresh');
F = load_benchmark_results(logreg_controller(fresh));
[~, ff] = ismember(T.case_id + "|" + T.solver, F.case_id + "|" + F.solver);
assert(all(ff > 0) && isequal(T.function_evaluations, F.function_evaluations(ff)) && ...
    isequal(T.iterations, F.iterations(ff)), 'Reuse is not equivalent to a rerun.');
% foreign runs are refused
other = cfg;
other.lambdas = 1e-2;
other.outputDirectory = fullfile(folder, 'other');
try
    bm_reuse_runs(other);
    error('bm:selfcheck', 'Foreign runs were accepted.');
catch err
    assert(strcmp(err.identifier, 'bm:config'), 'Wrong error for foreign runs: %s', err.message);
end
export_logreg_outputs(cfg);
tex = fileread(fullfile(cfg.outputDirectory, 'tables', 'logreg_by_dataset.tex'));
assert(contains(tex, '$1.43\cdot10^{-2}$') && contains(tex, '$2\cdot10^{-2}$'), ...
    'logreg_by_dataset.tex does not show lambda = 1/m.');
proto = fileread(fullfile(cfg.outputDirectory, 'protocol.txt'));
assert(contains(proto, 'lambda = 1/m added') && contains(proto, 'x0 = 0 added') && ...
    contains(proto, 'Runs reused'), 'protocol.txt does not record the sweep settings.');
assert(exist(fullfile(cfg.outputDirectory, 'histories_plots', ...
    'history_LR_one_lambda1overm_zero.pdf'), 'file') == 2, 'History plot of x0 = 0 missing.');
end

function check_logreg_large_1overm()
% Configuration: that of LOGREG_CONFIG with lambda = 1/m only, every solver run
cfg = logreg_large_1overm_config();
large = logreg_config();
assert(isempty(cfg.lambdas) && cfg.lambdaPerSample && isempty(cfg.importRuns) && ...
    all([cfg.solvers.enabled]), 'lambda = 1/m only, no import and all solvers are required.');
assert(isequal({cfg.datasets.name}, {large.datasets.name}) && cfg.addIntercept && ...
    cfg.relativeTolerance == large.relativeTolerance && isequaln(cfg.protocol, large.protocol) && ...
    cfg.timingRepeats == large.timingRepeats && ...
    (~isfield(cfg, 'starts') || isempty(cfg.starts)), ...
    'Data sets, intercept, x0 = 0, tolerance, budgets or timing differ from LOGREG_CONFIG.');
assert(isequal({cfg.solvers.name}, {large.solvers.name}), 'Solvers differ from LOGREG_CONFIG.');
for s = 1:numel(cfg.solvers)
    a = cfg.solvers(s).options; b = large.solvers(s).options;
    same = isequal(sort(fieldnames(a)), sort(fieldnames(b)));
    for f = fieldnames(a)'
        if ~same, break; end
        if isa(a.(f{1}), 'function_handle')     % separately created handles never compare equal
            same = isa(b.(f{1}), 'function_handle') && strcmp(func2str(a.(f{1})), func2str(b.(f{1})));
        else
            same = isequal(a.(f{1}), b.(f{1}));
        end
    end
    assert(same, 'Solver %s has other options than in LOGREG_CONFIG.', cfg.solvers(s).name);
end
root = fileparts(which('logreg_config'));
assert(~ismember(cfg.outputDirectory, {large.outputDirectory, fullfile(root, 'results_logreg'), ...
    fullfile(root, 'results_logreg_timing')}), 'The run would write into another results folder.');
assert(isequal(cfg.analysis.historyCases, {'LR_a9a_lambda1overm', 'LR_w8a_lambda1overm', ...
    'LR_realsim_lambda1overm', 'LR_rcv1_lambda1overm', 'LR_news20_lambda1overm'}), ...
    'History plots are not one per data set.');
% An empty cfg.lambdas is refused without lambdaPerSample
bad = cfg; bad.lambdaPerSample = false;
try
    logreg_controller(bad);
    error('bm:selfcheck', 'An empty cfg.lambdas was accepted.');
catch err
    assert(strcmp(err.identifier, 'bm:config'), 'Wrong error for empty lambdas: %s', err.message);
end
% Pipeline on a synthetic data set: lambda = 1/m, x0 = 0, intercept, relative tolerance
folder = fullfile(tempdir, sprintf('rhp_logreg_1overm_%s', ...
    char(datetime('now', 'Format', 'yyyyMMddHHmmssSSS'))));
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
[A, b] = synthetic_logreg_data(33, 80, 5);
write_libsvm(fullfile(folder, 'one'), A, b);
cfg.dataDirectory = folder;
cfg.datasets = struct('name', 'one', 'file', 'one', 'source', 'synthetic');
cfg.timingRepeats = 1;
cfg.verbose = false;
cfg.outputDirectory = fullfile(folder, 'out');
cfg.analysis.historyCases = {'LR_one_lambda1overm'};
write_protocol(cfg);
T = load_benchmark_results(logreg_controller(cfg));
assert(height(T) == numel(cfg.solvers) && all(T.case_id == "LR_one_lambda1overm") && ...
    all(T.start == "zero") && ~any(T.status == "implementation_error"), ...
    'The lambda = 1/m pipeline did not run every solver once from x0 = 0.');
I = readtable(fullfile(cfg.outputDirectory, 'instances.csv'), 'TextType', 'string');
problem = logreg_problem([A, ones(80, 1)], b, 1 / 80);
normF0 = norm(problem.F(zeros(6, 1)));
assert(height(I) == 1 && I.n == 6 && abs(I.lambda - 1 / 80) <= 1e-15 && I.lambda_rule == "1/m" && ...
    abs(I.norm_F0 - normF0) <= 1e-12 * normF0 && all(abs(T.tolerance - 1e-6 * normF0) <= 1e-18), ...
    'lambda = 1/m, the intercept or the relative tolerance is not used as documented.');
export_logreg_outputs(cfg);
assert(exist(fullfile(cfg.outputDirectory, 'histories_plots', 'history_LR_one_lambda1overm.pdf'), ...
    'file') == 2, 'History plot of the lambda = 1/m case missing.');
end

function check_logreg_curvature()
% Synthetic data set with one column of tiny curvature (a single entry 1e-3),
% so that the smallest eigenvalue of J(x*) is within 1e-8 of lambda.
folder = fullfile(tempdir, sprintf('rhp_logreg_curv_%s', ...
    char(datetime('now', 'Format', 'yyyyMMddHHmmssSSS'))));
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder, 's'));
[A, b] = synthetic_logreg_data(41, 60, 6);
A = [A, sparse(1, 1, 1e-3, 60, 1)];
write_libsvm(fullfile(folder, 'one'), A, b);
cfg = struct('dataDirectory', folder, 'datasets', struct('name', 'one', 'file', 'one'), ...
    'lambdas', 1e-2, 'lambdaPerSample', true, 'addIntercept', false);
[T, X, skipped] = logreg_curvature(cfg, 1000);
assert(height(T) == 2 && isempty(skipped) && isequal(T.lambda_rule, {'fixed'; '1/m'}) && ...
    abs(T.lambda(2) - 1 / 60) <= 1e-15 && all(T.n == 7), 'Rows, lambdas or sizes are wrong.');
for r = 1:2
    lambda = T.lambda(r);
    problem = logreg_problem(A, b, lambda);
    x = X{r};
    assert(T.newton_converged(r) && norm(problem.F(x)) <= 1e-12, 'Newton did not solve F = 0.');
    % eigenvalues against a finite-difference Jacobian at x*
    h = 1e-6; Jfd = zeros(7);
    for i = 1:7
        e = zeros(7, 1); e(i) = h;
        Jfd(:, i) = (problem.F(x + e) - problem.F(x - e)) / (2 * h);
    end
    ev = eig((Jfd + Jfd') / 2);
    assert(abs(ev(1) - T.mu_star(r)) <= 1e-7 && abs(ev(end) - T.L_star(r)) <= 1e-7, ...
        'mu_star or L_star differ from the eigenvalues of the Jacobian.');
    % lambda <= mu_star <= mu_upper <= mu_coord, L_star <= L_upper = c1
    assert(lambda <= T.mu_star(r) && T.mu_star(r) <= T.mu_upper(r) + 1e-14 && ...
        T.mu_upper(r) <= T.mu_coord(r) + 1e-14 && T.L_star(r) <= T.L_upper(r) + 1e-14, ...
        'The curvature bounds are not ordered.');
    assert(abs(T.L_upper(r) - (lambda + norm(full(A))^2 / 240)) <= 1e-12, 'L_upper is not c1.');
    assert(T.mu_star(r) - lambda <= 1e-8 && T.count_2lambda(r) >= 1, ...
        'The column of tiny curvature does not give mu_star close to lambda.');
end
assert(all(T.rank_A == 7) && all(abs(T.mu_star_range - T.mu_star) <= 1e-12), ...
    'A full-rank A must give rank n and mu_star_range = mu_star.');
% data sets with n > maxDimension are skipped
[T2, ~, skipped2] = logreg_curvature(cfg, 6);
assert(height(T2) == 0 && isequal(skipped2, {'one'}), 'A data set with n > maxDimension was used.');
% rank-deficient A (column 7 = column 1): J = lambda I on null(A), so mu_star = lambda,
% while on range(A') the smallest eigenvalue is that of the reduced problem
[A, b] = synthetic_logreg_data(43, 60, 6);
A = [A, A(:, 1)];
write_libsvm(fullfile(folder, 'two'), A, b);
cfg.datasets = struct('name', 'two', 'file', 'two');
cfg.lambdaPerSample = false;
[T3, X3] = logreg_curvature(cfg, 1000);
lambda = T3.lambda;
assert(T3.rank_A == 6 && abs(T3.mu_star - lambda) <= 1e-14 && T3.mu_star_range > lambda + 1e-6 && ...
    T3.mu_star_range <= T3.mu_range_upper + 1e-14, 'Rank deficiency is not handled as documented.');
% the range(A') value equals the second-smallest eigenvalue of J(x*) here (null(A) has dimension 1)
x = X3{1};
s = 1 ./ (1 + exp(-(b .* (A * x))));
J = full(A' * spdiags(s .* (1 - s), 0, 60, 60) * A) / 60 + lambda * eye(7);
ev = eig((J + J') / 2);
assert(abs(ev(2) - T3.mu_star_range) <= 1e-12, 'mu_star_range is not the eigenvalue on range(A'').');
end

function check_sensitivity_config()
cfg = sensitivity_config();
bm_validate_config(cfg);
main = benchmark_config();
assert(numel(cfg.solvers) == 28 && numel(cfg.sensitivity) == 28, ...
    'Sensitivity study does not have 28 variants.');
root = fileparts(which('benchmark_config'));
assert(~ismember(cfg.outputDirectory, {main.outputDirectory, ...
    fullfile(root, 'results_sensitivity')}), ...
    'Sensitivity study would write into another results folder.');
base = main.solvers(strcmp({main.solvers.name}, 'restarted_hybridplus')).options;
map = struct('t', {{'t'}}, 'sigma', {{'sigma'}}, 'rho', {{'rho'}}, 'eta', {{'tauFcn'}}, ...
    'initialStep', {{'initialStep'}}, 'stepBounds', {{'stepMin', 'stepMax'}});
for v = 1:numel(cfg.solvers)
    o = cfg.solvers(v).options;
    names = fieldnames(o);
    changed = {};
    for i = 1:numel(names)
        a = o.(names{i});
        if isfield(base, names{i})
            c = base.(names{i});
            if isa(a, 'function_handle'), a = func2str(a); c = func2str(c); end
            if ~isequal(a, c), changed{end+1} = names{i}; end %#ok<AGROW>
        else
            changed{end+1} = names{i}; %#ok<AGROW>
        end
    end
    factor = cfg.sensitivity(v).factor;
    switch factor
        case 'baseline'
            ok = isempty(changed) && isequal(cfg.solvers(v).fun, @restarted_hybridplus);
        case 'clipping'
            ok = isequal(changed, {'ell', 'u'}) && ...
                isequal(cfg.solvers(v).fun, @ds_restarted_hybridplus);
        otherwise
            ok = isequal(sort(changed), sort(map.(factor))) && ...
                isequal(cfg.solvers(v).fun, @restarted_hybridplus);
    end
    assert(ok, 'Variant %s changes more than its factor (%s).', cfg.solvers(v).name, ...
        strjoin(changed, ', '));
end
compat = [cfg.sensitivity(strcmp({cfg.sensitivity.factor}, 'clipping')).compatible];
assert(isequal(compat, [true true true true false false false false false]), ...
    'Compatibility flags of the clipping grid are wrong.');
% tiny run of the controller and the report
tNames = {cfg.sensitivity(strcmp({cfg.sensitivity.factor}, 't')).name};
cNames = {cfg.sensitivity(strcmp({cfg.sensitivity.factor}, 'clipping')).name};
keep = ismember({cfg.solvers.name}, [{'rh'}, tNames(1:2), cNames([3 7])]);
cfg.solvers = cfg.solvers(keep);
cfg.sensitivity = cfg.sensitivity(keep);
cfg.dimensions = 10;
cfg.problemIds = [5 13];
cfg.startIds = [1 2];
cfg.verbose = false;
cfg.outputDirectory = fullfile(tempdir, sprintf('rhp_sens_%s', ...
    char(datetime('now', 'Format', 'yyyyMMddHHmmssSSS'))));
cleanup = onCleanup(@() rmdir(cfg.outputDirectory, 's'));
benchmark_controller(cfg);
generate_sensitivity_report(cfg.outputDirectory, cfg);
S = readtable(fullfile(cfg.outputDirectory, 'sensitivity', 'sensitivity_summary.csv'), ...
    'TextType', 'string');
assert(height(S) == 5 && S.geomean_ratio_evaluations(S.variant == "rh") == 1, ...
    'Sensitivity summary malformed.');
for f = ["t", "clipping"]
    assert(exist(fullfile(cfg.outputDirectory, 'sensitivity', ...
        sprintf('profile_%s_function_evaluations.pdf', f)), 'file') == 2, ...
        'Missing sensitivity profile for %s.', f);
end
end

function check_tuning_config()
cfg = tuning_config(1);
bm_validate_config(cfg);
main = benchmark_config();
C = cfg.tuning.candidates;
assert(numel(cfg.solvers) == 576 && numel(C) == 576 && cfg.tuning.tolFraction == 0.01, ...
    'Stage 1 does not have 576 candidates with tolerance 0.01.');
assert(isequal(cfg.dimensions, [1500 3000 100000 300000]) && ...
    isempty(intersect(cfg.dimensions, main.dimensions)), ...
    'The training dimensions are not 1500, 3000, 1e5, 3e5 or overlap the test dimensions.');
assert(isequal(cfg.problemIds, main.problemIds) && isequal(cfg.startIds, main.startIds) && ...
    isequal(cfg.protocol, main.protocol) && cfg.seed == main.seed, ...
    'The training suite does not use the problems, starts and protocol of the benchmark.');
assert(all(cellfun(@(f) isequal(f, @restarted_hybridplus), {cfg.solvers.fun})), ...
    'Stage 1 must tune restarted_hybridplus (B_k = I).');
keys = arrayfun(@(c) sprintf('%s|%g|%g|%g|%s|%g|%g', c.initialStep, c.t, c.rho, c.sigma, ...
    c.eta, c.stepMin, c.stepMax), C, 'UniformOutput', false);
assert(numel(unique(keys)) == 576, 'Stage-1 candidates are not distinct.');
assert(isequal(unique({C.initialStep}), {'fd', 'secant'}) && isequal(unique([C.t]), [0.9 0.95 0.99]) && ...
    isequal(unique([C.rho]), [0.1 0.3 0.5 0.7]) && isequal(unique([C.sigma]), [1e-5 1e-4 1e-3 1e-2]) && ...
    numel(unique({C.eta})) == 3 && isequal(unique([C.stepMin]), [1e-10 1e-6]), ...
    'Stage-1 grid differs from the agreed grid.');
assert(sum([C.changed] == 0) == 1 && strcmp(C([C.changed] == 0).initialStep, 'secant'), ...
    'Exactly one candidate must equal the first-round values.');
for k = [1 137 576]
    o = cfg.solvers(k).options; c = C(k);
    assert(strcmp(cfg.solvers(k).name, c.name) && o.t == c.t && o.rho == c.rho && ...
        o.sigma == c.sigma && strcmp(o.initialStep, c.initialStep) && ...
        o.stepMin == c.stepMin && o.stepMax == c.stepMax && ...
        strcmp(func2str(o.tauFcn), func2str(hybridplus_eta(c.eta))), ...
        'Options of candidate %s do not match its description.', c.name);
end
cfg2 = tuning_config(2, C(137));
bm_validate_config(cfg2);
D = cfg2.tuning.candidates;
assert(numel(cfg2.solvers) == 4 && all(cellfun(@(f) isequal(f, @ds_restarted_hybridplus), ...
    {cfg2.solvers.fun})) && all([D.u] ./ [D.ell] < 10 / 9) && ...
    all([D.t] == C(137).t) && all(strcmp({D.eta}, C(137).eta)) && ...
    isequal(cfg2.dimensions, cfg.dimensions), ...
    'Stage 2 is not ds_restarted_hybridplus with the stage-1 values and compatible intervals.');
assert(~strcmp(cfg.outputDirectory, cfg2.outputDirectory) && ...
    ~strcmp(cfg.outputDirectory, main.outputDirectory), 'Tuning output folders clash.');
end

function check_tuning_selection()
% Hand-made example, N = 200 cases, slack floor(0.01*200) = 2:
%   a solves all, 10 evaluations per case        (changed 1)
%   b fails case 1, 8 per case                    (changed 2)
%   c fails cases 1-3 (197 < 198: outside A), 5   (changed 0)
%   d fails cases 1-2, 8 per case                 (changed 1)
% A = {a, b, d}; common cases 3..200; costs 1980, 1584, 1584; the tie
% b/d is broken by the number of changed parameters: d.
N = 200;
cases = "k" + (1:N)';
fails = {[], 1, 1:3, 1:2};
perCase = [10 8 5 8];
names = ["a" "b" "c" "d"];
T = table();
for c = 1:4
    ok = true(N, 1); ok(fails{c}) = false;
    T = [T; table(cases, repmat(names(c), N, 1), ok, repmat(perCase(c), N, 1), ...
        'VariableNames', {'case_id', 'solver', 'success', 'function_evaluations'})]; %#ok<AGROW>
end
cand = struct('name', {'a', 'b', 'c', 'd'}, 'changed', {1, 2, 0, 1});
[best, R] = select_tuning_candidate(T, cand, 0.01);
assert(best == 4 && isequal(R.name(1:3)', {'d', 'b', 'a'}) && ...
    isequal(R.evaluations_on_common(1:3)', [1584 1584 1980]) && ...
    ~R.in_tolerance_set(strcmp(R.name, 'c')) && R.common_cases(1) == 198, ...
    'Selection rule (ii) gives the wrong candidate on the hand-made example.');
cand(4).changed = 3;
assert(select_tuning_candidate(T, cand, 0.01) == 2, 'Tie-break by changed parameters wrong.');
threw = false;
try
    select_tuning_candidate(T(2:end, :), cand, 0.01);
catch err
    threw = strcmp(err.identifier, 'bm:analysis');
end
assert(threw, 'An incomplete tuning run was not refused.');
end

function check_run_tuning_and_guard()
folder = fullfile(tempdir, sprintf('rhp_tuning_%s', ...
    char(datetime('now', 'Format', 'yyyyMMddHHmmssSSS'))));
cleanup = onCleanup(@() rmdir(folder, 's'));
sel = run_tuning(struct('dimensions', 10, 'problemIds', [5 13], 'startIds', [1 2], ...
    'candidates', [1 2 3], 'outputDirectory', folder, 'verbose', false));
files = {'selected_parameters.mat', 'selected_parameters.txt', 'tuning_report.txt', ...
    'stage1_ranking.csv', 'stage2_ranking.csv', fullfile('stage1', 'raw_runs.csv'), ...
    fullfile('stage2', 'raw_runs.csv')};
for i = 1:numel(files)
    assert(exist(fullfile(folder, files{i}), 'file') == 2, 'run_tuning did not write %s.', files{i});
end
cfg1 = tuning_config(1);
C = cfg1.tuning.candidates(1:3);
assert(ismember(sel.stage1Candidate, {C.name}) && strcmp(sel.round, 'round2') && ...
    ismember(sel.ell, [0.99 0.95 0.92 0.96]) && sel.u / sel.ell < 10 / 9, ...
    'run_tuning returned an invalid selection.');
T1 = load_benchmark_results(fullfile(folder, 'stage1', 'raw_runs.csv'));
assert(height(T1) == 3 * 4, 'Stage 1 of the tiny tuning run has %d rows, expected 12.', height(T1));
% the guard accepts exactly the recorded selection
file = fullfile(folder, 'selected_parameters.mat');
bm_require_tuned_parameters(sel, file);
bad = sel; bad.rho = bad.rho + 0.1;
first = hybridplus_parameters();
for P = {bad, first}
    threw = false;
    try
        bm_require_tuned_parameters(P{1}, file);
    catch err
        threw = strcmp(err.identifier, 'bm:config');
    end
    assert(threw, 'The parameter guard accepted values that differ from the tuning record.');
end
end
