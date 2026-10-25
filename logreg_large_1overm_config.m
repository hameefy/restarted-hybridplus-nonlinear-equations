function cfg = logreg_large_1overm_config()
%LOGREG_LARGE_1OVERM_CONFIG The five large data sets with lambda = 1/m.
%
%   CFG = LOGREG_LARGE_1OVERM_CONFIG() describes the experiment run by
%   RUN_LOGREG_LARGE_1OVERM_BENCHMARKS: the data sets, intercept, x0 = 0,
%   relative tolerance, budgets, solvers and timing of LOGREG_CONFIG, with
%   the single value lambda = 1/m per data set (m = number of samples; the
%   default C = 1 of LIBLINEAR). Every solver is run (no import); gnbfgs
%   keeps its dimension cap (a9a and w8a only). The results of LOGREG_CONFIG
%   (lambda = 1e-4, results_logreg_tuned/) are unchanged.
%
%   Decision of the authors (25 Oct 2026): the five large data sets also
%   get lambda = 1/m, from x0 = 0.

cfg = logreg_config();
cfg.lambdas = [];
cfg.lambdaPerSample = true;
for s = 1:numel(cfg.solvers)
    cfg.solvers(s).enabled = true;
end
cfg.importRuns = [];
root = fileparts(mfilename('fullpath'));
cfg.outputDirectory = fullfile(root, 'results_logreg_large_1overm');
cfg.analysis.historyCases = arrayfun(@(d) sprintf('LR_%s_lambda1overm', d.name), ...
    cfg.datasets, 'UniformOutput', false);
end
