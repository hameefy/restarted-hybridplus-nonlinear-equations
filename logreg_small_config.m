function cfg = logreg_small_config()
%LOGREG_SMALL_CONFIG Logistic regression on eleven small LIBSVM data sets.
%
%   CFG = LOGREG_SMALL_CONFIG() describes the experiment run by
%   RUN_LOGREG_SMALL_BENCHMARKS: the gradient equation F(u) = grad G(u) = 0
%   of l2-regularised logistic regression (LOGREG_PROBLEM),
%     G(u) = (1/N) sum_i log(1 + exp(-c_i l_i'u)) + (eta/2) ||u||^2,
%   on the eleven LIBSVM files w1a.t-w8a.t, svmguide4.t, phishing.txt and
%   fourclass_scale.txt, with eleven random starts per data set, for
%   eta = 0.1 (first draft) and eta = 1e-4 (the value of LOGREG_CONFIG). It
%   is added to LOGREG_CONFIG (five large data sets, lambda = 1e-4, x0 = 0),
%   whose settings and results are unchanged.
%
%   Decisions of the authors (23 Oct 2026): the eleven data sets of the
%   first draft; both eta = 0.1 and eta = 1e-4, with the budgets of
%   LOGREG_CONFIG (5000 iterations, 10000 residual evaluations) for both;
%   starting points and no intercept as in the first draft.
%   Settings taken from the experiment of the first draft (data sets,
%   eta = 0.1, starting points, eleven starts, no intercept, tolerance),
%   with these corrections of its script:
%     - the same budgets for every solver (the first script applied the
%       evaluation budget to one solver only);
%     - every call of F counted by the common oracle, as in the main suite;
%     - each start is a separate case: medians over the starts and
%       performance profiles over all 121 cases, failures kept, instead of
%       means over the repeats (a mean over repeats that include failures
%       is not a cost);
%     - the final residual of every solver recorded from its own run (the
%       first script stored the residual of the first solver for all three);
%     - the timing is the median of three timed calls after a warm-up;
%     - fixed seeds, so the starts are reproducible and identical for every
%       solver.
%   Labels: svmguide4 has six classes (+-1, +-2, +-3) and is made binary by
%   the sign of the label, as in the first draft's script; phishing.txt has
%   labels {0, 1} -> {-1, +1}; the other files have labels {-1, +1}.
%
%   Data: the eleven files in data/libsvm_small/ (not tracked by git), from
%   https://www.csie.ntu.edu.tw/~cjlin/libsvmtools/datasets/. w8a.t must be
%   the LIBSVM test file (14951 rows), not the training file w8a.

root = fileparts(mfilename('fullpath'));

% ------------------------------------------------------------------
% Data sets
% ------------------------------------------------------------------
cfg.dataDirectory = fullfile(root, 'data', 'libsvm_small');
cfg.datasets = struct('name', {}, 'file', {}, 'source', {}, 'labelRule', {});
for k = 1:8
    name = sprintf('w%da', k);
    cfg.datasets(end+1) = struct('name', name, 'file', [name '.t'], ...
        'source', [name '.t'], 'labelRule', 'two-class');
end
cfg.datasets(end+1) = struct('name', 'svmguide4', 'file', 'svmguide4.t', ...
    'source', 'svmguide4.t', 'labelRule', 'sign');
cfg.datasets(end+1) = struct('name', 'phishing', 'file', 'phishing.txt', ...
    'source', 'phishing', 'labelRule', 'two-class');
cfg.datasets(end+1) = struct('name', 'fourclass', 'file', 'fourclass_scale.txt', ...
    'source', 'fourclass_scale', 'labelRule', 'two-class');

% ------------------------------------------------------------------
% Problem and starting points
% ------------------------------------------------------------------
cfg.lambdas = [0.1, 1e-4];          % first draft; value of LOGREG_CONFIG
cfg.addIntercept = false;           % as in the first draft (n = number of features)
cfg.starts = struct('rule', 'uniform', 'count', 11, 'scale', 0.5, 'seed', 42);
cfg.relativeTolerance = [];
cfg.absoluteTolerance = 1e-6;       % success iff ||F(u_k)|| <= 1e-6, as in the main suite

% ------------------------------------------------------------------
% Protocol (identical for every solver)
% ------------------------------------------------------------------
cfg.protocol = struct( ...
    'tolerance', NaN, ...           % replaced by cfg.absoluteTolerance in the controller
    'maxIterations', 5000, ...      % as in LOGREG_CONFIG, for both values of eta
    'maxFunctionEvaluations', 10000, ...
    'recordHistory', true);

% ------------------------------------------------------------------
% Solvers: those of LOGREG_CONFIG, all enabled, same parameters.
% gnbfgs keeps its dimension cap (11500), so it runs on every data set here.
% ------------------------------------------------------------------
large = logreg_config();
cfg.solvers = large.solvers;
for s = 1:numel(cfg.solvers)
    cfg.solvers(s).enabled = true;
end

% ------------------------------------------------------------------
% Execution
% ------------------------------------------------------------------
cfg.timingRepeats = 3;              % median of three timed calls
cfg.warmUp = true;
cfg.resume = true;
cfg.stopOnError = false;
cfg.saveHistories = true;
cfg.verbose = true;
cfg.outputDirectory = fullfile(root, 'results_logreg_small');
cfg.importRuns = [];                % every solver is run

% ------------------------------------------------------------------
% Analysis: profiles over all cases; residual histories of the first
% start of every data set, for each eta (one figure each)
% ------------------------------------------------------------------
cfg.dimensions = Inf;               % no dimension loop; used by BENCHMARK_SUBSETS only
cfg.analysis = large.analysis;
cfg.analysis.historyCases = {};
for lambda = cfg.lambdas
    cfg.analysis.historyCases = [cfg.analysis.historyCases, arrayfun(@(d) ...
        sprintf('LR_%s_lambda%.0e_rand01', d.name, lambda), cfg.datasets, ...
        'UniformOutput', false)];
end
end
