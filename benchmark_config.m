function cfg = benchmark_config()
%BENCHMARK_CONFIG All experimental settings in one visible place.
%
%   CFG = BENCHMARK_CONFIG() returns the configuration of the main
%   benchmark: restarted hybridplus (B_k = I, the main method), diagonally
%   scaled restarted hybridplus, dfsane, dprpplus and gnbfgs on P1-P15,
%   n in {6500, 11500, 550000, 1000000}, guess1-guess10. Edit this file
%   (or modify the returned structure before calling BENCHMARK_CONTROLLER)
%   to change the experiment. Nothing in the solvers or the controller
%   hard-codes any of these choices.
%
%   Parameters:
%   * Stopping rule: success iff ||F(x_k)|| <= 1e-6 within 1000 iterations
%     and 2000 residual evaluations; otherwise "F".
%   * Starts: guess1-guess10; guess8 excluded for P2.
%   * restarted_hybridplus / ds_restarted_hybridplus: the values of
%     HYBRIDPLUS_PARAMETERS (second tuning round, RUN_TUNING, on the
%     training dimensions 1500, 3000, 100000 and 300000, which are disjoint
%     from the dimensions above). ds_restarted_hybridplus also uses the
%     clipping interval [ell, u] selected there among intervals that
%     satisfy the compatibility condition for P11-P15.
%   * dfsane: the values printed in Section 4 of La Cruz, Martinez and
%     Raydan (2006): sigmaMin = 1e-10, sigmaMax = 1e10, sigma0 = 1,
%     tauMin = 0.1, tauMax = 0.5, gamma = 1e-4, M = 10,
%     eta_k = ||F(x_0)||/(1+k)^2.
%   * dprpplus: theta = 1, rho = 0.2 (paper); sigma = 0.01,
%     tau_k = exp(-(k+1)^(k+1)), ell = 1e-10, u = 1e10 (not stated in the
%     paper; chosen by the authors).
%   * gnbfgs: r = 0.1, rho = sqrt(0.9), sigma1 = sigma2 = 1e-5,
%     lambda_{-1} = 0.01, eps_k = 1/(k+1)^2, B_0 = I (Li-Fukushima 1999);
%     dense matrix, so runs are capped at n <= 11500.
%   dfsane, dprpplus and gnbfgs are not rerun: their code, the problems,
%   the starts and the protocol are unchanged, so their runs are imported
%   (cfg.importRuns): dfsane and dprpplus from results_main/ (13 Oct 2026),
%   gnbfgs from results/ (3 Oct 2026).

root = fileparts(mfilename('fullpath'));
P = hybridplus_parameters();
cfg.hybridplus = P;

% ------------------------------------------------------------------
% Benchmark suite
% ------------------------------------------------------------------
cfg.dimensions = [6500, 11500, 550000, 1000000];
cfg.problemIds = 1:15;            % see PROBLEM_REGISTRY
cfg.startIds = 1:10;              % guess1..guess10 (see PROBLEM_STARTS)
cfg.seed = 20260930;              % random starts use RandStream(seed + n)

% ------------------------------------------------------------------
% Protocol (identical for every solver)
% ------------------------------------------------------------------
cfg.protocol = struct( ...
    'tolerance', 1e-6, ...
    'maxIterations', 1000, ...
    'maxFunctionEvaluations', 2000, ...
    'recordHistory', true);

% ------------------------------------------------------------------
% Solvers: name, function handle, enabled flag, solver-specific options.
% Every solver has the signature  result = solver(problem, x0, options).
% ------------------------------------------------------------------
cfg.solvers = struct('name', {}, 'fun', {}, 'enabled', {}, 'options', {});
cfg.solvers(end+1) = struct('name', 'restarted_hybridplus', ...
    'fun', @restarted_hybridplus, 'enabled', true, ...
    'options', hybridplus_options(P, false));
cfg.solvers(end+1) = struct('name', 'ds_restarted_hybridplus', ...
    'fun', @ds_restarted_hybridplus, 'enabled', true, ...
    'options', hybridplus_options(P, true));
cfg.solvers(end+1) = struct('name', 'dfsane', ...
    'fun', @dfsane, 'enabled', false, 'options', struct( ...
    'sigmaMin', 1e-10, 'sigmaMax', 1e10, 'sigma0', 1, 'tauMin', 0.1, ...
    'tauMax', 0.5, 'gamma', 1e-4, 'M', 10, ...
    'etaFcn', @(k, normF0) normF0 ./ (1 + k).^2));
cfg.solvers(end+1) = struct('name', 'dprpplus', ...
    'fun', @dprpplus, 'enabled', false, 'options', struct( ...
    'ell', 1e-10, 'u', 1e10, 'theta', 1, 'rho', 0.2, 'sigma', 0.01, ...
    'tauFcn', @(k) exp(-(k + 1).^(k + 1))));
cfg.solvers(end+1) = struct('name', 'gnbfgs', ...
    'fun', @gnbfgs, 'enabled', false, 'options', struct( ...
    'r', 0.1, 'rho', sqrt(0.9), 'sigma1', 1e-5, 'sigma2', 1e-5, ...
    'lambdaMinus1', 0.01, 'epsFcn', @(k) 1 ./ (k + 1).^2, ...
    'maxDimension', 11500));

% ------------------------------------------------------------------
% Execution
% ------------------------------------------------------------------
cfg.timingRepeats = 1;      % >1: rerun each case, report the median time
cfg.warmUp = true;          % one untimed call per solver before the suite
cfg.resume = true;          % skip (case, solver) pairs already in raw_runs.csv
cfg.stopOnError = false;    % false: log implementation errors and continue
cfg.saveHistories = true;   % per-case residual histories (for plots)
cfg.verbose = true;
% Fresh output folder: results/ and results_main/ hold the earlier runs and
% are never written to (with cfg.resume = true, pointing the controller at
% them would skip every run already logged there).
cfg.outputDirectory = fullfile(root, 'results_main_tuned');
% Runs copied from earlier results instead of being rerun (BM_IMPORT_RUNS).
cfg.importRuns = struct( ...
    'solvers', {{'dfsane', 'dprpplus'}, {'gnbfgs'}}, ...
    'sourceFile', {fullfile(root, 'results_main', 'raw_runs.csv'), ...
                   fullfile(root, 'results', 'raw_runs.csv')});

% ------------------------------------------------------------------
% Analysis (performance profiles and tables)
% ------------------------------------------------------------------
cfg.analysis.metrics = {'iterations', 'function_evaluations', 'elapsed_seconds'};
cfg.analysis.metricLabels = {'Iter', 'FuncEvals', 'ElapsedSec'};
cfg.analysis.metricFloor = struct('iterations', 1, ...
    'function_evaluations', 1, 'elapsed_seconds', 1e-6);
cfg.analysis.tauMax = [];          % [] = automatic (largest finite ratio)
cfg.analysis.log2Scale = false;    % true: plot against log2(tau) (only if logTauAxis is false)
cfg.analysis.logTauAxis = true;    % logarithmic tau axis, ticks labelled in tau
cfg.analysis.plotTitles = false;   % no titles; the figures are captioned in the paper
cfg.analysis.legendPlacement = struct( ...   % per-profile overrides of 'best'
    'spd_elapsed_seconds', [0.50 0.58]);    % keep clear of the gnbfgs tail
cfg.analysis.referenceSolver = 'restarted_hybridplus';
cfg.analysis.historyCases = {'P11_n6500_guess1', 'P05_n6500_guess1'};
end
