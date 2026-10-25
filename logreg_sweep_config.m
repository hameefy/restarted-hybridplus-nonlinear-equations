function cfg = logreg_sweep_config()
%LOGREG_SWEEP_CONFIG Sweep of the regularisation parameter, eleven small data sets.
%
%   CFG = LOGREG_SWEEP_CONFIG() describes the experiment run by
%   RUN_LOGREG_SWEEP_BENCHMARKS: the eleven data sets, solvers, budgets,
%   tolerance and random starts of LOGREG_SMALL_CONFIG, with
%     lambda in {1e-1, 1e-2, 1e-3, 1e-4} and lambda = 1/m per data set
%       (m = number of samples; the default C = 1 of LIBLINEAR, whose
%       objective w'w/2 + C sum log(1 + exp(-y_i w'x_i)) is m*C times ours
%       with lambda = 1/(m*C));
%     x0 = 0 added before the eleven random starts (12 starts per data set).
%   This is a study of how the difficulty of the problem depends on lambda,
%   not a tuning: the solver parameters are those of the other experiments.
%   It gives 11 x 5 x 12 = 660 cases per solver.
%
%   Decisions of the authors (25 Oct 2026): run the lambda sweep with
%   lambda = 1/m included; x0 = 0 in all logistic regression experiments;
%   mention lambda = 1/m (LIBLINEAR default, with a citation) in the paper.
%
%   The cases with lambda in {1e-1, 1e-4} and the random starts have the
%   same ids, data, starts and settings as in results_logreg_small/. Set
%   cfg.reuseRunsFrom to that folder to copy those 1452 runs (and their
%   histories) instead of rerunning them; protocol.txt records the reuse.
%   The default is '' (every case is run).

cfg = logreg_small_config();
cfg.lambdas = [1e-1, 1e-2, 1e-3, 1e-4];
cfg.lambdaPerSample = true;
cfg.starts.includeZero = true;
root = fileparts(mfilename('fullpath'));
cfg.outputDirectory = fullfile(root, 'results_logreg_sweep');
cfg.reuseRunsFrom = '';             % or fullfile(root, 'results_logreg_small')

% Residual histories of the start x0 = 0 for every data set and lambda
tags = [arrayfun(@(v) sprintf('lambda%.0e', v), cfg.lambdas, 'UniformOutput', false), ...
    {'lambda1overm'}];
cfg.analysis.historyCases = {};
for t = 1:numel(tags)
    cfg.analysis.historyCases = [cfg.analysis.historyCases, arrayfun(@(d) ...
        sprintf('LR_%s_%s_zero', d.name, tags{t}), cfg.datasets, 'UniformOutput', false)];
end
end
