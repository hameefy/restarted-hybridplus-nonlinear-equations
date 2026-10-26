function [T, X, skipped] = logreg_curvature(cfg, maxDimension)
%LOGREG_CURVATURE Curvature of the logistic regression Jacobian at x = 0 and at x*.
%
%   [T, X, SKIPPED] = LOGREG_CURVATURE(CFG, MAXDIMENSION) uses the data sets,
%   intercept and values of lambda of a logistic regression configuration
%   CFG (fields dataDirectory, datasets, lambdas, addIntercept and,
%   optionally, lambdaPerSample, as in LOGREG_CONTROLLER) and returns one row
%   of T per data set with n <= MAXDIMENSION and value of lambda:
%     mu_coord        lambda + min_j (1/(4m)) sum_i a_ij^2: the Rayleigh
%                     quotient of J(0) along the coordinate direction of
%                     least curvature
%     mu_upper        smallest eigenvalue of J(0) = (1/(4m)) A'A + lambda I.
%                     Since D(x) <= I/4, J(x) <= J(0) for every x, so mu_upper
%                     bounds the smallest eigenvalue of J(x) from above for
%                     EVERY x; mu_upper <= mu_coord
%     L_upper         largest eigenvalue of J(0), the constant c1 of the
%                     logistic regression proposition
%     newton_*        damped Newton method from x0 = 0 (backtracking on ||F||):
%                     iterations, final ||F|| and whether ||F|| <= 1e-12
%     mu_star, L_star smallest and largest eigenvalues of J(x*), x* the Newton
%                     solution; kappa_star = L_star / mu_star
%     count_2lambda, count_10lambda  number of eigenvalues of J(x*) that are
%                     <= 2 lambda and <= 10 lambda
%     rank_A          numerical rank r of A (singular values above
%                     max(m, n) * eps(sigma_1)); sigma_ratio = sigma_n / sigma_1.
%                     On null(A), J(x) = lambda I for every x.
%     mu_range_upper  lambda + sigma_r^2/(4m), an upper bound for the smallest
%                     eigenvalue of J(x) restricted to range(A') at every x
%     mu_star_range   smallest eigenvalue of J(x*) restricted to range(A')
%                     (V_r' J(x*) V_r, V_r the right singular vectors of the
%                     r nonzero singular values). From x0 = 0, every iterate
%                     of a method whose steps are combinations of values of F
%                     lies in range(A') in exact arithmetic, since F(x) is in
%                     range(A') for x in range(A').
%     count_range_2lambda, count_range_10lambda  eigenvalues of V_r' J(x*) V_r
%                     that are <= 2 lambda and <= 10 lambda
%   X{r} is the Newton solution of row r. SKIPPED lists the data sets with
%   n > MAXDIMENSION (dense n-by-n matrices are formed). The solvers of the
%   benchmark are not called; this is a diagnostic of the problems only.

newtonTolerance = 1e-12;
newtonMaxIterations = 100;
rows = {};
X = {};
skipped = {};
for d = 1:numel(cfg.datasets)
    ds = cfg.datasets(d);
    labelRule = 'two-class';
    if isfield(ds, 'labelRule') && ~isempty(ds.labelRule), labelRule = ds.labelRule; end
    [A, b, info] = read_libsvm(fullfile(cfg.dataDirectory, ds.file), true, labelRule);
    if cfg.addIntercept
        A = [A, ones(size(A, 1), 1)]; %#ok<AGROW> one extra column
    end
    [m, n] = size(A);
    if n > maxDimension
        skipped{end+1} = ds.name; %#ok<AGROW>
        continue;
    end
    lambdas = cfg.lambdas(:)';
    rules = repmat({'fixed'}, 1, numel(lambdas));
    if isfield(cfg, 'lambdaPerSample') && isequal(cfg.lambdaPerSample, true)
        lambdas(end+1) = 1 / info.m; %#ok<AGROW>
        rules{end+1} = '1/m'; %#ok<AGROW>
    end
    AtA = full(A' * A);
    colCurvature = full(sum(A.^2, 1)) / (4 * m);
    [~, S, V] = svd(full(A), 'econ');
    sv = diag(S);
    r = sum(sv > max(m, n) * eps(sv(1)));
    Vr = V(:, 1:r);
    clear S V
    for q = 1:numel(lambdas)
        lambda = lambdas(q);
        clock = tic;
        problem = logreg_problem(A, b, lambda);
        J0 = AtA / (4 * m) + lambda * eye(n);
        ev0 = eig((J0 + J0') / 2);
        [x, it, normF] = newton(problem, A, b, lambda, newtonTolerance, newtonMaxIterations);
        Js = jacobian(A, b, x, lambda);
        evs = eig(Js);
        Jr = Vr' * Js * Vr;
        evr = eig((Jr + Jr') / 2);
        rows(end+1, :) = {ds.name, rules{q}, lambda, m, n, cfg.addIntercept, ...
            lambda + min(colCurvature), ev0(1), ev0(end), it, normF, ...
            normF <= newtonTolerance, evs(1), evs(end), evs(end) / evs(1), ...
            sum(evs <= 2 * lambda), sum(evs <= 10 * lambda), ...
            r, sv(end) / sv(1), lambda + sv(r)^2 / (4 * m), evr(1), ...
            sum(evr <= 2 * lambda), sum(evr <= 10 * lambda), toc(clock)}; %#ok<AGROW>
        X{end+1, 1} = x; %#ok<AGROW>
    end
end
if isempty(rows), rows = cell(0, 24); end
T = cell2table(rows, 'VariableNames', {'dataset', 'lambda_rule', 'lambda', 'm', 'n', ...
    'intercept', 'mu_coord', 'mu_upper', 'L_upper', 'newton_iterations', ...
    'newton_residual', 'newton_converged', 'mu_star', 'L_star', 'kappa_star', ...
    'count_2lambda', 'count_10lambda', 'rank_A', 'sigma_ratio', 'mu_range_upper', ...
    'mu_star_range', 'count_range_2lambda', 'count_range_10lambda', 'seconds'});
end

function [x, k, normF] = newton(problem, A, b, lambda, tolerance, maxIterations)
% Damped Newton method from x = 0 with backtracking on ||F||. The Newton
% direction is a descent direction of ||F||^2/2 (its slope is -||F||^2), so
% the backtracking ends unless rounding prevents any decrease; the method
% then stops and the residual reached is reported.
x = zeros(size(A, 2), 1);
F = problem.F(x);
normF = norm(F);
k = 0;
while normF > tolerance && k < maxIterations
    dx = -(jacobian(A, b, x, lambda) \ F);
    t = 1;
    accepted = false;
    while t >= 1e-12
        Ft = problem.F(x + t * dx);
        if norm(Ft) <= (1 - 1e-4 * t) * normF
            accepted = true;
            break;
        end
        t = t / 2;
    end
    if ~accepted, break; end
    x = x + t * dx; F = Ft; normF = norm(F); k = k + 1;
end
end

function J = jacobian(A, b, x, lambda)
% J(x) = (1/m) A' D(x) A + lambda I, D = diag(s (1 - s)), s = s(b_i a_i'x).
m = size(A, 1);
s = 1 ./ (1 + exp(-(b .* (A * x))));
J = full(A' * spdiags(s .* (1 - s), 0, m, m) * A) / m + lambda * eye(size(A, 2));
J = (J + J') / 2;
end
