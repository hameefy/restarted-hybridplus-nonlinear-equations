function cfg = sensitivity_config()
%SENSITIVITY_CONFIG One-factor-at-a-time sensitivity study.
%
%   CFG = SENSITIVITY_CONFIG() returns a configuration for
%   BENCHMARK_CONTROLLER on the full suite of BENCHMARK_CONFIG (P1-P15,
%   n in {6500, 11500, 550000, 1000000}, all starts, same protocol). The
%   solvers are variants of the main method restarted_hybridplus; each
%   variant changes ONE parameter from its default (HYBRIDPLUS_PARAMETERS)
%   to every other level of the grids
%     t             0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.99
%     sigma         1e-2, 1e-3, 1e-4, 1e-5
%     rho           0.1, 0.3, 0.5, 0.7, 0.9
%     eta_k         2^-k, (k+1)^-2, 0.01*2^-k
%     initial step  'unit', 'secant', 'fd'
%     step bounds   [1e-6, 1e6], [1e-10, 1e10]
%   and, for ds_restarted_hybridplus (other parameters at their defaults),
%   every clipping interval [ell, u] of
%     (0.99,1), (0.96,1.06), (0.95,1), (0.92,1), (0.9,1), (0.5,1), (0.5,2),
%     (0.1,10), (1e-10,1e10),
%   the default interval included. Since every tuned value lies in these
%   grids, the study has 1 + 6 + 3 + 4 + 2 + 2 + 1 + 9 = 28 variants. The
%   compatibility condition holds for P11-P15 simultaneously iff
%   u/ell < 10/9 (P13 binds); cfg.sensitivity.compatible records it. The
%   grids were fixed before any run (those of the first study, extended by
%   the levels of the second tuning round).
%
%   cfg.sensitivity is a struct array (one entry per solver) with fields
%   name, factor ('baseline', 't', 'sigma', 'rho', 'eta', 'initialStep',
%   'stepBounds', 'clipping'), level (text used in tables and legends) and
%   compatible.

cfg = benchmark_config();
P = cfg.hybridplus;
root = fileparts(mfilename('fullpath'));
cfg.outputDirectory = fullfile(root, 'results_sensitivity_tuned');
cfg.saveHistories = false;
cfg.importRuns = [];               % nothing is imported into this study
cfg.analysis.historyCases = {};
cfg.analysis.legendPlacement = struct();
cfg.analysis.referenceSolver = 'rh';

solvers = struct('name', {}, 'fun', {}, 'enabled', {}, 'options', {});
meta = struct('name', {}, 'factor', {}, 'level', {}, 'compatible', {});
same = @(a, b) abs(a - b) <= 1e-12 * max(abs(a), abs(b));

add('rh', @restarted_hybridplus, P, false, 'baseline', 'default', true);
for t = [0.1 0.3 0.5 0.7 0.9 0.95 0.99]
    if same(t, P.t), continue; end
    add(sprintf('rh_t%s', tag(t)), @restarted_hybridplus, setfield(P, 't', t), false, ...
        't', sprintf('t = %g', t), true); %#ok<SFLD>
end
for sigma = [1e-2 1e-3 1e-4 1e-5]
    if same(sigma, P.sigma), continue; end
    add(sprintf('rh_sigma%s', tag(sigma)), @restarted_hybridplus, ...
        setfield(P, 'sigma', sigma), false, 'sigma', sprintf('sigma = %g', sigma), true); %#ok<SFLD>
end
for rho = [0.1 0.3 0.5 0.7 0.9]
    if same(rho, P.rho), continue; end
    add(sprintf('rh_rho%s', tag(rho)), @restarted_hybridplus, setfield(P, 'rho', rho), ...
        false, 'rho', sprintf('rho = %g', rho), true); %#ok<SFLD>
end
etaTags = struct('label', hybridplus_eta(), 'tag', {'2mk', 'invsq', 'small'});
for e = etaTags
    if strcmp(e.label, P.eta), continue; end
    add(['rh_eta_' e.tag], @restarted_hybridplus, setfield(P, 'eta', e.label), false, ...
        'eta', ['eta_k = ' e.label], true); %#ok<SFLD>
end
for rule = {'unit', 'secant', 'fd'}
    if strcmp(rule{1}, P.initialStep), continue; end
    labels = struct('unit', 'unit', 'secant', 'secant', 'fd', 'finite difference');
    add(['rh_step_' rule{1}], @restarted_hybridplus, setfield(P, 'initialStep', rule{1}), ...
        false, 'initialStep', labels.(rule{1}), true); %#ok<SFLD>
end
bounds = [1e-6 1e6; 1e-10 1e10];
for b = 1:size(bounds, 1)
    if same(bounds(b, 1), P.stepMin) && same(bounds(b, 2), P.stepMax), continue; end
    Q = P; Q.stepMin = bounds(b, 1); Q.stepMax = bounds(b, 2);
    add(sprintf('rh_bounds%s', tag(bounds(b, 1))), @restarted_hybridplus, Q, false, ...
        'stepBounds', sprintf('[%g, %g]', bounds(b, 1), bounds(b, 2)), true);
end
clipping = [0.99 1; 0.96 1.06; 0.95 1; 0.92 1; 0.9 1; 0.5 1; 0.5 2; 0.1 10; 1e-10 1e10];
for i = 1:size(clipping, 1)
    Q = P; Q.ell = clipping(i, 1); Q.u = clipping(i, 2);
    level = sprintf('[%g, %g]', Q.ell, Q.u);
    if same(Q.ell, P.ell) && same(Q.u, P.u), level = [level ' (default)']; end %#ok<AGROW>
    add(sprintf('dsrh_l%s_u%s', tag(Q.ell), tag(Q.u)), @ds_restarted_hybridplus, Q, true, ...
        'clipping', level, Q.u / Q.ell < 10 / 9);
end
cfg.solvers = solvers;
cfg.sensitivity = meta;

    function add(name, fun, Q, withClipping, factor, level, compatible)
        solvers(end+1) = struct('name', name, 'fun', fun, 'enabled', true, ...
            'options', hybridplus_options(Q, withClipping));
        meta(end+1) = struct('name', name, 'factor', factor, 'level', level, ...
            'compatible', compatible);
    end
end

function s = tag(v)
% Identifier-safe text for a parameter value: 0.95 -> 0p95, 1e-05 -> 1em05.
s = strrep(strrep(strrep(sprintf('%g', v), '.', 'p'), '-', 'm'), '+', '');
end
