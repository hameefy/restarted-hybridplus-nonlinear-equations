function result = lbfgs(problem, x0, options)
%LBFGS Limited-memory BFGS with a strong Wolfe line search (reference method).
%
%   RESULT = LBFGS(PROBLEM, X0, OPTIONS) minimises phi from X0 for a problem
%   whose residual is a gradient, F = grad phi. PROBLEM must provide, in
%   addition to the field F used by the equation solvers, a field
%     objective   function handle, [phi, g] = objective(x), g = grad phi(x).
%   It is used only for the logistic regression application, as a
%   reference from optimisation; it is not a derivative-free method.
%
%   Method (J. Nocedal and S. J. Wright, Numerical Optimization, 2nd ed.,
%   Springer, 2006): two-loop recursion (Algorithm 7.4) with
%   H_k^0 = gamma_k I, gamma_k = s'y / y'y (eq. 7.20), the last `memory`
%   pairs (s, y), and a line search satisfying the strong Wolfe conditions
%     phi(x + a p) <= phi(x) + c1 a g'p,   |g(x + a p)'p| <= c2 |g'p|
%   (Algorithms 3.5 and 3.6; the zoom phase interpolates by the quadratic
%   through phi(lo), phi'(lo), phi(hi), safeguarded to the middle 80% of the
%   bracket). Initial trial a = 1 for k >= 1 and a = 1/||g_0|| for k = 0.
%   A pair with s'y <= 0 is not stored (cannot occur under strong Wolfe for
%   c2 < 1, kept as a safeguard). If p is not a descent direction, the
%   memory is cleared and p = -g.
%
%   Attainable accuracy: the sufficient-decrease test compares values of
%   phi. Near a minimiser, phi(x) - phi(x*) is about ||g||^2/(2c) for a
%   curvature c, so once ||g|| falls below about sqrt(2 c eps |phi|) no
%   trial can be certified and the run ends with 'line_search_failure'.
%   The equation solvers test ||F||^2, which tends to zero, and are not
%   limited in this way. Report this when a tolerance is near that level.
%
%   Counting and stopping follow the benchmark protocol: every call of
%   the objective counts as one evaluation (OBJECTIVEORACLE); success iff
%   ||g(x_k)|| = ||F(x_k)|| <= tolerance. A trial with a non-finite value
%   is rejected (phi taken as Inf).
%
%   Options (choices of the authors of the benchmark; textbook values):
%     memory = 5, c1 = 1e-4, c2 = 0.9, maxLineSearch = 30 (trials per
%     iteration), stepMax = 1e10, plus the protocol options.

if nargin < 3, options = struct(); end
solverName = 'lbfgs';
defaults = bm_common_defaults();
defaults.memory = 5;
defaults.c1 = 1e-4;
defaults.c2 = 0.9;
defaults.maxLineSearch = 30;
defaults.stepMax = 1e10;
options = bm_merge_options(options, defaults, solverName);
x = bm_validate_common(problem, x0, options, solverName);
if ~isfield(problem, 'objective') || ~isa(problem.objective, 'function_handle')
    error('bm:invalidProblem', '%s: problem.objective must be a function handle.', ...
        solverName);
end
if ~(isnumeric(options.memory) && isscalar(options.memory) && options.memory >= 1 && ...
        options.memory == floor(options.memory))
    error('bm:invalidOptions', '%s: memory must be a positive integer.', solverName);
end
bm_require_scalar(options.c1, 'c1', solverName, 0, 1);
bm_require_scalar(options.c2, 'c2', solverName, options.c1, 1);
if ~(isnumeric(options.maxLineSearch) && isscalar(options.maxLineSearch) && ...
        options.maxLineSearch >= 1 && options.maxLineSearch == floor(options.maxLineSearch))
    error('bm:invalidOptions', '%s: maxLineSearch must be a positive integer.', solverName);
end
bm_require_scalar(options.stepMax, 'stepMax', solverName, 1, Inf, true, false);

oracle = ObjectiveOracle(problem.objective, numel(x), options.maxFunctionEvaluations);
history = bm_history('init', options.maxIterations, options.recordHistory);
k = 0;
status = ''; %#ok<NASGU> defensive default; every exit path sets it
message = '';
g = [];
S = zeros(numel(x), 0); Y = S;

try
    [phi, g, valid] = oracle.evaluate(x);
    if ~valid
        result = bm_make_result(solverName, x, [], 'invalid_initial_point', ...
            'phi(x0) or grad phi(x0) is not finite and real.', 0, oracle, 0, history, options);
        return;
    end
    history = bm_history('record', history, 0, norm(g), NaN, false);

    while true
        if norm(g) <= options.tolerance
            status = 'success';
            break;
        end
        if k >= options.maxIterations
            status = 'max_iterations';
            message = 'iteration limit reached.';
            break;
        end

        p = -two_loop(g, S, Y);
        if ~(g' * p < 0) || any(~isfinite(p))
            S = S(:, []); Y = Y(:, []);
            p = -g;
        end
        if k == 0
            alpha0 = 1 / norm(g);
        else
            alpha0 = 1;
        end
        [alpha, phiNew, gNew, ok] = wolfe_search(oracle, x, phi, g, p, alpha0, options);
        if ~ok
            status = 'line_search_failure';
            message = 'no step satisfying the strong Wolfe conditions was found.';
            break;
        end

        s = alpha * p;
        y = gNew - g;
        if s' * y > 0
            S = [S, s]; Y = [Y, y]; %#ok<AGROW> at most `memory` columns
            if size(S, 2) > options.memory
                S(:, 1) = []; Y(:, 1) = [];
            end
        end
        x = x + s; phi = phiNew; g = gNew;
        k = k + 1;
        history = bm_history('record', history, k, norm(g), alpha, false);
    end
catch err
    if strcmp(err.identifier, 'bm:budgetExhausted')
        status = 'max_function_evaluations';
        message = err.message;
    else
        rethrow(err);
    end
end

result = bm_make_result(solverName, x, g, status, message, k, oracle, 0, ...
    history, options);
end

% ======================================================================
function r = two_loop(g, S, Y)
% H_k g by the two-loop recursion; H_k^0 = gamma I, gamma = s'y/y'y.
m = size(S, 2);
if m == 0
    r = g;
    return;
end
q = g;
a = zeros(m, 1);
rhoInv = sum(S .* Y, 1)';
for i = m:-1:1
    a(i) = (S(:, i)' * q) / rhoInv(i);
    q = q - a(i) * Y(:, i);
end
gamma = rhoInv(m) / (Y(:, m)' * Y(:, m));
r = gamma * q;
for i = 1:m
    b = (Y(:, i)' * r) / rhoInv(i);
    r = r + S(:, i) * (a(i) - b);
end
end

function [alpha, phiA, gA, ok] = wolfe_search(oracle, x, phi0, g0, p, alpha, options)
% Strong Wolfe line search (Nocedal-Wright Algorithms 3.5-3.6).
dphi0 = g0' * p;
c1 = options.c1; c2 = options.c2;
aPrev = 0; phiPrev = phi0; dphiPrev = dphi0;
ok = false; phiA = phi0; gA = g0;
trials = 0;
while trials < options.maxLineSearch
    [phiA, gA, valid] = oracle.evaluate(x + alpha * p);
    trials = trials + 1;
    dphiA = Inf;
    if valid, dphiA = gA' * p; end
    if ~valid || phiA > phi0 + c1 * alpha * dphi0 || (trials > 1 && phiA >= phiPrev)
        [alpha, phiA, gA, ok] = zoom(oracle, x, p, phi0, dphi0, ...
            aPrev, phiPrev, dphiPrev, alpha, phiA, trials, options);
        return;
    end
    if abs(dphiA) <= -c2 * dphi0
        ok = true;
        return;
    end
    if dphiA >= 0
        [alpha, phiA, gA, ok] = zoom(oracle, x, p, phi0, dphi0, ...
            alpha, phiA, dphiA, aPrev, phiPrev, trials, options);
        return;
    end
    aPrev = alpha; phiPrev = phiA; dphiPrev = dphiA;
    alpha = min(2 * alpha, options.stepMax);
end
end

function [alpha, phiA, gA, ok] = zoom(oracle, x, p, phi0, dphi0, ...
    lo, phiLo, dphiLo, hi, phiHi, trials, options)
ok = false; alpha = lo; phiA = phiLo; gA = [];
while trials < options.maxLineSearch
    width = hi - lo;
    if abs(width) <= eps(max(abs(lo), abs(hi)))
        return;
    end
    denom = 2 * (phiHi - phiLo - dphiLo * width);
    trial = lo - dphiLo * width^2 / denom;
    a = min(lo, hi) + 0.1 * abs(width);
    b = max(lo, hi) - 0.1 * abs(width);
    if ~isfinite(trial) || trial < a || trial > b
        trial = min(max(trial, a), b);
        if ~isfinite(trial), trial = 0.5 * (lo + hi); end
    end
    [phiT, gT, valid] = oracle.evaluate(x + trial * p);
    trials = trials + 1;
    if ~valid || phiT > phi0 + options.c1 * trial * dphi0 || phiT >= phiLo
        hi = trial; phiHi = phiT;
    else
        dphiT = gT' * p;
        if abs(dphiT) <= -options.c2 * dphi0
            alpha = trial; phiA = phiT; gA = gT; ok = true;
            return;
        end
        if dphiT * (hi - lo) >= 0
            hi = lo; phiHi = phiLo;
        end
        lo = trial; phiLo = phiT; dphiLo = dphiT;
    end
end
end
