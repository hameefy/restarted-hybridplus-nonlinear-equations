function cfg = sensitivity_config()
%SENSITIVITY_CONFIG One-factor-at-a-time sensitivity study.
%
%   CFG = SENSITIVITY_CONFIG() returns a configuration for
%   BENCHMARK_CONTROLLER on the full suite of BENCHMARK_CONFIG (P1-P15,
%   n in {6500, 11500, 550000, 1000000}, all starts, same protocol). The
%   solvers are variants of the main method hybridplus_cr; each variant
%   changes ONE parameter from its default (t = 0.95, sigma = 1e-4,
%   rho = 0.5, tau_k = 2^{-k}, secant initial trial):
%     t            0.1, 0.3, 0.5, 0.7, 0.9, 0.99
%     sigma        1e-2, 1e-3, 1e-5
%     rho          0.1, 0.3, 0.7, 0.9
%     tau_k        (k+1)^{-2},  0.01*2^{-k}
%     initial step 'unit', 'fd'
%   and, for the diagonally scaled generalisation (restarted_hybridplus,
%   other parameters at their defaults), the clipping interval [ell, u]:
%     (0.99,1), (0.95,1), (0.9,1), (0.5,1), (0.5,2), (0.1,10), (1e-10,1e10).
%   The compatibility condition holds for P11-P15 simultaneously iff
%   u/ell < 10/9 (P13 binds); cfg.sensitivity.compatible records it. The
%   grids were fixed before any run.
%
%   cfg.sensitivity is a struct array (one entry per solver) with fields
%   name, factor ('baseline', 't', 'sigma', 'rho', 'tau', 'initialStep',
%   'clipping') and level (text used in tables and legends).

cfg = benchmark_config();
root = fileparts(mfilename('fullpath'));
cfg.outputDirectory = fullfile(root, 'results_sensitivity');
cfg.saveHistories = false;
cfg.importRuns = [];               % nothing is imported into this study
cfg.analysis.historyCases = {};
cfg.analysis.legendPlacement = struct();

base = cfg.solvers(strcmp({cfg.solvers.name}, 'hybridplus_cr')).options;
solvers = struct('name', {}, 'fun', {}, 'enabled', {}, 'options', {});
meta = struct('name', {}, 'factor', {}, 'level', {}, 'compatible', {});

add('cr', @hybridplus_cr, struct(), 'baseline', 'default', true);
for t = [0.1 0.3 0.5 0.7 0.9 0.99]
    add(sprintf('cr_t%s', tag(t)), @hybridplus_cr, struct('t', t), 't', ...
        sprintf('t = %g', t), true);
end
for sigma = [1e-2 1e-3 1e-5]
    add(sprintf('cr_sigma%s', tag(sigma)), @hybridplus_cr, struct('sigma', sigma), ...
        'sigma', sprintf('sigma = %g', sigma), true);
end
for rho = [0.1 0.3 0.7 0.9]
    add(sprintf('cr_rho%s', tag(rho)), @hybridplus_cr, struct('rho', rho), 'rho', ...
        sprintf('rho = %g', rho), true);
end
add('cr_tau_invsq', @hybridplus_cr, struct('tauFcn', @(k) 1 ./ (k + 1).^2), ...
    'tau', 'tau_k = (k+1)^{-2}', true);
add('cr_tau_small', @hybridplus_cr, struct('tauFcn', @(k) 0.01 * 2.^(-k)), ...
    'tau', 'tau_k = 0.01*2^{-k}', true);
add('cr_step_unit', @hybridplus_cr, struct('initialStep', 'unit'), 'initialStep', ...
    'unit', true);
add('cr_step_fd', @hybridplus_cr, struct('initialStep', 'fd'), 'initialStep', ...
    'finite difference', true);
clipping = [0.99 1; 0.95 1; 0.9 1; 0.5 1; 0.5 2; 0.1 10; 1e-10 1e10];
for i = 1:size(clipping, 1)
    ell = clipping(i, 1); u = clipping(i, 2);
    add(sprintf('rhp_l%s_u%s', tag(ell), tag(u)), @restarted_hybridplus, ...
        struct('ell', ell, 'u', u), 'clipping', sprintf('[%g, %g]', ell, u), ...
        u / ell < 10 / 9);
end
cfg.solvers = solvers;
cfg.sensitivity = meta;
cfg.analysis.referenceSolver = 'cr';

    function add(name, fun, override, factor, level, compatible)
        options = bm_merge_structs(base, override);
        solvers(end+1) = struct('name', name, 'fun', fun, 'enabled', true, ...
            'options', options);
        meta(end+1) = struct('name', name, 'factor', factor, 'level', level, ...
            'compatible', compatible);
    end
end

function s = tag(v)
% Identifier-safe text for a parameter value: 0.95 -> 0p95, 1e-05 -> 1em05.
s = strrep(strrep(strrep(sprintf('%g', v), '.', 'p'), '-', 'm'), '+', '');
end
