%RUN_LOGREG_CURVATURE Curvature of the logistic regression problems (diagnostic).
%
%   With the repository folder as the current folder:
%       run_self_checks          % must print "All self checks passed."
%       run_logreg_curvature     % -> results_logreg_curvature/curvature.csv
%
%   For every data set with n <= 1000 and every value of lambda of the
%   logistic regression experiments, LOGREG_CURVATURE computes the smallest
%   and largest eigenvalues of J(0) = A'A/(4m) + lambda I (an upper bound for
%   J(x) at every x) and of J(x*), where x* is computed by a damped Newton
%   method from x0 = 0, the numerical rank of A, and the smallest eigenvalue
%   of J(x*) restricted to range(A') (the subspace that contains every
%   iterate started from x0 = 0). Data sets and lambdas:
%     the eleven small data sets of LOGREG_SWEEP_CONFIG (no intercept),
%       lambda in {1e-1, 1e-2, 1e-3, 1e-4} and 1/m;
%     a9a and w8a of LOGREG_CONFIG (intercept), lambda = 1e-4 and 1/m
%       (real-sim, rcv1 and news20 have n > 1000 and are not included).
%   No solver of the benchmark is run. Expected time: about a minute.
%
%   Decision of the authors (26 Oct 2026): test the explanation of the
%   logistic regression results by the smallest eigenvalue of J(x*).
%   The restriction to range(A') was added after the first run (26 Oct),
%   which showed that A is rank deficient on most data sets, so that the
%   smallest eigenvalue of J(x*) equals lambda there.

setup_paths();
root = fileparts(mfilename('fullpath'));
outDir = fullfile(root, 'results_logreg_curvature');
if ~exist(outDir, 'dir'), mkdir(outDir); end
maxDimension = 1000;

small = logreg_sweep_config();
large = logreg_large_1overm_config();
large.lambdas = logreg_config().lambdas;        % 1e-4, plus 1/m
large.datasets = large.datasets(ismember({large.datasets.name}, {'a9a', 'w8a'}));

[Tsmall, ~, skippedSmall] = logreg_curvature(small, maxDimension);
[Tlarge, ~, skippedLarge] = logreg_curvature(large, maxDimension);
T = [Tsmall; Tlarge];
writetable(T, fullfile(outDir, 'curvature.csv'));

fid = fopen(fullfile(outDir, 'protocol.txt'), 'w');
fprintf(fid, 'Logistic regression curvature diagnostic\n');
fprintf(fid, 'Generated: %s\n', char(datetime('now')));
fprintf(fid, 'MATLAB: %s\n', version);
fprintf(fid, 'Small data sets: %s (%s), intercept %d\n', strjoin({small.datasets.name}, ', '), ...
    small.dataDirectory, small.addIntercept);
fprintf(fid, 'Large data sets: %s (%s), intercept %d\n', strjoin({large.datasets.name}, ', '), ...
    large.dataDirectory, large.addIntercept);
fprintf(fid, 'lambda (small): %s and 1/m; lambda (large): %s and 1/m\n', ...
    mat2str(small.lambdas), mat2str(large.lambdas));
fprintf(fid, 'Newton: from x0 = 0, backtracking on ||F||, stop at ||F|| <= 1e-12 or 100 iterations\n');
fprintf(fid, 'Skipped (n > %d): %s\n', maxDimension, strjoin([skippedSmall, skippedLarge], ', '));
fclose(fid);

fprintf('%-10s %-6s %9s %9s %9s %9s %5s %9s %5s %9s\n', 'data set', 'lambda', 'value', ...
    'mu_star', 'mu_range', 'L_star', 'rank', 'mu_upper', 'it', '||F||');
for r = 1:height(T)
    fprintf('%-10s %-6s %9.2e %9.2e %9.2e %9.2e %5d %9.2e %5d %9.2e\n', T.dataset{r}, ...
        T.lambda_rule{r}, T.lambda(r), T.mu_star(r), T.mu_star_range(r), T.L_star(r), ...
        T.rank_A(r), T.mu_upper(r), T.newton_iterations(r), T.newton_residual(r));
end
if ~all(T.newton_converged)
    warning('bm:newton', 'Newton did not reach ||F|| <= 1e-12 on %d row(s); see curvature.csv.', ...
        sum(~T.newton_converged));
end
fprintf('Results: %s\n', fullfile(outDir, 'curvature.csv'));
