function cfg = logreg_config()
%LOGREG_CONFIG Settings of the logistic regression application.
%
%   CFG = LOGREG_CONFIG() describes the experiment run by
%   RUN_LOGREG_BENCHMARKS: the gradient equation F(x) = grad phi(x) = 0 of
%   l2-regularised logistic regression (LOGREG_PROBLEM) on public LIBSVM
%   binary classification data sets, for every regularisation parameter in
%   cfg.lambdas, from x0 = 0.
%
%   Why this problem class: J(x) = (1/m) A'D(x)A + lambda I is symmetric with
%   lambda I <= J(x) <= (lambda + ||A||_2^2/(4m)) I for every x, so the
%   assumptions of the convergence theory hold with computable constants
%   (see LOGREG_PROBLEM). hybridplus_cr is covered for every lambda;
%   restarted_hybridplus is run with the clipping interval [ellAdmissible, 1]
%   computed for each instance so that the compatibility condition holds.
%
%   Data: download the files listed in cfg.datasets from
%   https://www.csie.ntu.edu.tw/~cjlin/libsvmtools/datasets/binary.html,
%   decompress the .bz2 files, and place them in cfg.dataDirectory
%   (data/libsvm/ in this repository; the folder is not tracked by git).
%   The data sets are not redistributed with this code.
%
%   All settings below were fixed by the authors before any run.

root = fileparts(mfilename('fullpath'));

% ------------------------------------------------------------------
% Data sets (training files of the LIBSVM collection)
% ------------------------------------------------------------------
cfg.dataDirectory = fullfile(root, 'data', 'libsvm');
cfg.datasets = struct('name', {}, 'file', {}, 'source', {});
cfg.datasets(end+1) = struct('name', 'a9a', 'file', 'a9a', 'source', 'a9a');
cfg.datasets(end+1) = struct('name', 'w8a', 'file', 'w8a', 'source', 'w8a');
cfg.datasets(end+1) = struct('name', 'realsim', 'file', 'real-sim', ...
    'source', 'real-sim.bz2');
cfg.datasets(end+1) = struct('name', 'rcv1', 'file', 'rcv1_train.binary', ...
    'source', 'rcv1_train.binary.bz2');
cfg.datasets(end+1) = struct('name', 'news20', 'file', 'news20.binary', ...
    'source', 'news20.binary.bz2');

% ------------------------------------------------------------------
% Problem
% ------------------------------------------------------------------
cfg.lambdas = 1e-4;                 % a single value, fixed before any run
cfg.addIntercept = true;            % column of ones, regularised (decision 2c)
cfg.relativeTolerance = 1e-6;       % success iff ||F(x_k)|| <= 1e-6 ||F(x_0)||

% ------------------------------------------------------------------
% Protocol (identical for every solver; tolerance set per instance as
% relativeTolerance * ||F(x_0)||, x_0 = 0 being common to all solvers)
% ------------------------------------------------------------------
cfg.protocol = struct( ...
    'tolerance', NaN, ...           % replaced per instance by the controller
    'maxIterations', 5000, ...      % larger than in the main suite: c1/lambda is
    'maxFunctionEvaluations', 10000, ... % large for lambda = 1e-4 (see instances.csv)
    'recordHistory', true);

% ------------------------------------------------------------------
% Solvers. instanceOptions: [] or a function of the instance constants
% (see LOGREG_PROBLEM) returning options merged for that instance only.
% Compared here (decision of the authors): hybridplus_cr, restarted_hybridplus
% and the reference method lbfgs. dfsane, dprpplus and gnbfgs are listed for
% completeness but disabled: their papers report no logistic regression
% application.
% ------------------------------------------------------------------
main = benchmark_config();
pick = @(name) main.solvers(strcmp({main.solvers.name}, name));
cfg.solvers = struct('name', {}, 'fun', {}, 'enabled', {}, 'options', {}, ...
    'instanceOptions', {});
for name = {'hybridplus_cr', 'restarted_hybridplus', 'dfsane', 'dprpplus', 'gnbfgs'}
    s = pick(name{1});
    s.instanceOptions = [];
    s.enabled = ismember(name{1}, {'hybridplus_cr', 'restarted_hybridplus'});
    cfg.solvers(end+1) = s;
end
cfg.solvers(2).instanceOptions = @(c) struct('ell', c.ellAdmissible, 'u', 1);
cfg.solvers(end+1) = struct('name', 'lbfgs', 'fun', @lbfgs, 'enabled', true, ...
    'options', struct('memory', 5, 'c1', 1e-4, 'c2', 0.9, ...
    'maxLineSearch', 30, 'stepMax', 1e10), 'instanceOptions', []);

% ------------------------------------------------------------------
% Execution
% ------------------------------------------------------------------
cfg.timingRepeats = 1;
cfg.warmUp = true;
cfg.resume = true;
cfg.stopOnError = false;
cfg.saveHistories = true;
cfg.verbose = true;
cfg.outputDirectory = fullfile(root, 'results_logreg');

% ------------------------------------------------------------------
% Analysis
% ------------------------------------------------------------------
cfg.dimensions = Inf;               % no dimension loop; used by BENCHMARK_SUBSETS only
cfg.analysis = main.analysis;
cfg.analysis.legendPlacement = struct();
cfg.analysis.historyCases = {'LR_rcv1_lambda1e-04', 'LR_news20_lambda1e-04'};
end
