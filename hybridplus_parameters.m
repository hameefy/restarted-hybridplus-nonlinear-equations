function P = hybridplus_parameters()
%HYBRIDPLUS_PARAMETERS Parameters of restarted hybridplus used in the benchmark.
%
%   P = HYBRIDPLUS_PARAMETERS() is the single source of the parameters of
%   restarted hybridplus (RESTARTED_HYBRIDPLUS, B_k = I, the main method)
%   and of diagonally scaled restarted hybridplus (DS_RESTARTED_HYBRIDPLUS):
%     initialStep, t, sigma, rho, eta, stepMin, stepMax   both methods
%     ell, u                                               scaled method only
%   eta is the label of the summable sequence eta_k of the line search
%   (HYBRIDPLUS_ETA); P.tauFcn is its function handle (the solver option).
%   The solvers use these values as their defaults, and BENCHMARK_CONFIG,
%   SENSITIVITY_CONFIG and LOGREG_CONFIG take them from here.
%
%   P.round records where the values come from:
%     'round1'  first tuning (3 Oct 2026, training set n = 1500): the
%               initial-trial rule and t were selected; sigma, rho, eta,
%               the step bounds and (ell, u) were fixed without tuning.
%               These values produced results_main/, results_sensitivity/,
%               results_logreg/ and results_logreg_timing/.
%     'round2'  second tuning (RUN_TUNING; training dimensions 1500, 3000,
%               100000, 300000): every value selected by the rule of
%               SELECT_TUNING_CANDIDATE. The selection is recorded in
%               results_tuning2/selected_parameters.mat, and
%               BM_REQUIRE_TUNED_PARAMETERS checks that this file agrees
%               with it before the reruns start.
%   After RUN_TUNING, replace the values below by those printed in
%   results_tuning2/selected_parameters.txt and set P.round = 'round2'.

P.round = 'round1';
P.initialStep = 'secant';
P.t = 0.95;
P.sigma = 1e-4;
P.rho = 0.5;
P.eta = '2^-k';
P.stepMin = 1e-6;
P.stepMax = 1e6;
P.ell = 0.95;
P.u = 1;
P.tauFcn = hybridplus_eta(P.eta);
end
