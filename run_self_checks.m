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
    @check_sensitivity_config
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
res = restarted_hybridplus(problem, 1, opts);
assert(res.success && res.iterations == 2 && res.restarts == 1 && res.x == 0, ...
    'Restarted hybridplus does not reproduce the scalar example (x1=-0.5, restart, x2=0).');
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
names = {'restarted_hybridplus', 'hybridplus_cr', 'dfsane', 'dprpplus', 'gnbfgs'};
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
assert(strcmp(cfg.initialStepRule, 'secant') && cfg.t == 0.95, ...
    'benchmark_config does not use the secant rule and t = 0.95.');
names = {'restarted_hybridplus', 'hybridplus_cr'};
for i = 1:numel(names)
    o = cfg.solvers(strcmp({cfg.solvers.name}, names{i})).options;
    assert(o.t == 0.95 && strcmp(o.initialStep, 'secant'), ...
        '%s is not configured with t = 0.95 and the secant rule.', names{i});
end
assert(isequal({cfg.solvers.name}, ...
    {'hybridplus_cr', 'restarted_hybridplus', 'dfsane', 'dprpplus', 'gnbfgs'}) && ...
    isequal([cfg.solvers.enabled], [true true true true false]), ...
    'Expected hybridplus_cr (first), restarted_hybridplus, dfsane, dprpplus enabled and gnbfgs disabled.');
assert(isequal(cfg.importRuns.solvers, {'gnbfgs'}) && ...
    endsWith(cfg.importRuns.sourceFile, fullfile('results', 'raw_runs.csv')), ...
    'gnbfgs runs are not imported from results/raw_runs.csv.');
assert(~strcmp(cfg.outputDirectory, fullfile(fileparts(which('benchmark_config')), 'results')), ...
    'benchmark_config must not write into results/ (the earlier run).');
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
% the defaults must be the benchmark values (secant rule, t = 0.95)
a = restarted_hybridplus(problem, x0, struct());
b = restarted_hybridplus(problem, x0, struct('initialStep', 'secant', 't', 0.95));
assert(isequal(a.iterations, b.iterations) && isequal(a.functionEvaluations, ...
    b.functionEvaluations) && isequal(a.x, b.x), 'Defaults differ from secant, t = 0.95.');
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
cfg.solvers(strcmp({cfg.solvers.name}, 'gnbfgs')).enabled = true;   % test every solver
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
src.verbose = false; src.warmUp = false;
src.outputDirectory = fullfile(root, 'source');
srcRaw = benchmark_controller(src);
% target: import gnbfgs, then run hybridplus_cr
cfg = src;
cfg.outputDirectory = fullfile(root, 'target');
cfg.importRuns = struct('solvers', {{'gnbfgs'}}, 'sourceFile', srcRaw);
for s = 1:numel(cfg.solvers)
    cfg.solvers(s).enabled = strcmp(cfg.solvers(s).name, 'hybridplus_cr');
end
assert(bm_import_runs(cfg) == 4, 'Expected 4 imported gnbfgs runs.');
assert(bm_import_runs(cfg) == 0, 'A second import duplicated runs.');
benchmark_controller(cfg);
T = load_benchmark_results(fullfile(cfg.outputDirectory, 'raw_runs.csv'));
S = load_benchmark_results(srcRaw);
assert(height(T) == 8 && sum(T.solver == "gnbfgs") == 4 && ~any(T.solver == "dprpplus"), ...
    'Target does not hold 4 imported gnbfgs runs and 4 new hybridplus_cr runs.');
assert(numel(unique(T.run_id)) == height(T), 'Imported run_ids are not unique.');
G = T(T.solver == "gnbfgs", :); Sg = S(S.solver == "gnbfgs", :);
[~, j] = ismember(G.case_id, Sg.case_id);
assert(isequal(G.iterations, Sg.iterations(j)) && isequal(G.function_evaluations, ...
    Sg.function_evaluations(j)) && isequal(G.status, Sg.status(j)) && ...
    all(startsWith(G.message, "[imported from ")), 'Imported rows differ from the source.');
h = load(fullfile(cfg.outputDirectory, 'histories', 'P13_n10_guess1.mat'), 'caseHistory');
assert(all(isfield(h.caseHistory, {'gnbfgs', 'hybridplus_cr'})), ...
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
% the equation solvers solve the same problem
for name = {'hybridplus_cr', 'restarted_hybridplus', 'dfsane'}
    opts = struct('tolerance', 1e-8);
    if strcmp(name{1}, 'restarted_hybridplus'), opts.ell = 0.99; opts.u = 1; end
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
assert(isequal({cfg.solvers([cfg.solvers.enabled]).name}, {'hybridplus_cr', ...
    'restarted_hybridplus', 'dfsane', 'dprpplus', 'gnbfgs', 'lbfgs'}), ...
    'The logistic regression study does not compare all six solvers.');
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
end

function check_sensitivity_config()
cfg = sensitivity_config();
bm_validate_config(cfg);
main = benchmark_config();
assert(numel(cfg.solvers) == 25 && numel(cfg.sensitivity) == 25, ...
    'Sensitivity study does not have 25 variants.');
assert(~strcmp(cfg.outputDirectory, main.outputDirectory), ...
    'Sensitivity study would write into the main results folder.');
base = main.solvers(strcmp({main.solvers.name}, 'hybridplus_cr')).options;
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
            ok = isempty(changed) && isequal(cfg.solvers(v).fun, @hybridplus_cr);
        case 'clipping'
            ok = isempty(setdiff(changed, {'ell', 'u'})) && ...
                isequal(cfg.solvers(v).fun, @restarted_hybridplus);
        otherwise
            map = struct('t', 't', 'sigma', 'sigma', 'rho', 'rho', 'tau', 'tauFcn', ...
                'initialStep', 'initialStep');
            ok = isequal(changed, {map.(factor)}) && isequal(cfg.solvers(v).fun, @hybridplus_cr);
    end
    assert(ok, 'Variant %s changes more than its factor (%s).', cfg.solvers(v).name, ...
        strjoin(changed, ', '));
end
compat = [cfg.sensitivity(strcmp({cfg.sensitivity.factor}, 'clipping')).compatible];
assert(isequal(compat, [true true false false false false false]), ...
    'Compatibility flags of the clipping grid are wrong.');
% tiny run of the controller and the report
keep = ismember({cfg.solvers.name}, {'cr', 'cr_t0p5', 'cr_t0p9', 'rhp_l0p95_u1', 'rhp_l0p5_u2'});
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
assert(height(S) == 5 && S.geomean_ratio_evaluations(S.variant == "cr") == 1, ...
    'Sensitivity summary malformed.');
for f = ["t", "clipping"]
    assert(exist(fullfile(cfg.outputDirectory, 'sensitivity', ...
        sprintf('profile_%s_function_evaluations.pdf', f)), 'file') == 2, ...
        'Missing sensitivity profile for %s.', f);
end
end
