function cfg = tuning_config(stage, stage1Choice)
%TUNING_CONFIG Second tuning round of restarted hybridplus (decisions of 15 Oct 2026).
%
%   CFG = TUNING_CONFIG(1) is the configuration of stage 1: a joint grid
%   over all parameters of restarted hybridplus (B_k = I, the main method),
%     initialStep  'secant', 'fd'          (the unit rule was clearly worst
%                                           in the first round)
%     t            0.9, 0.95, 0.99
%     rho          0.1, 0.3, 0.5, 0.7
%     sigma        1e-2, 1e-3, 1e-4, 1e-5
%     eta_k        2^-k, (k+1)^-2, 0.01*2^-k
%     [stepMin, stepMax]   [1e-6, 1e6], [1e-10, 1e10]
%   that is, 2*3*4*4*3*2 = 576 candidates, named c001 ... c576 in this
%   (fixed) order.
%
%   CFG = TUNING_CONFIG(2, STAGE1CHOICE) is the configuration of stage 2:
%   diagonally scaled restarted hybridplus with the parameters selected in
%   stage 1 (STAGE1CHOICE, an element of the stage-1 candidate list) and
%   the clipping intervals
%     [ell, u] = [0.99, 1], [0.95, 1], [0.92, 1], [0.96, 1.06],
%   named d1 ... d4. All four satisfy u/ell < 10/9, i.e. the compatibility
%   condition for P11-P15, so the theory covers the SPD experiments.
%
%   Training set (both stages): P1-P15, all admissible starts, at
%   n in {1500, 3000, 100000, 300000}: 4 x 149 = 596 cases. These
%   dimensions are disjoint from the test dimensions of BENCHMARK_CONFIG,
%   on which nothing is tuned. Protocol, problems and starts are those of
%   BENCHMARK_CONFIG. The other solvers play no role.
%
%   The selection rule (SELECT_TUNING_CANDIDATE) and the tolerance
%   cfg.tuning.tolFraction = 0.01 were fixed before any tuning run. The
%   reference values for its last tie-break are those of the first round
%   (secant, t = 0.95, rho = 0.5, sigma = 1e-4, eta_k = 2^-k,
%   [1e-6, 1e6]; [ell, u] = [0.95, 1]).
%
%   cfg.tuning has fields stage, tolFraction, reference and candidates
%   (struct array: name, initialStep, t, rho, sigma, eta, stepMin, stepMax,
%   ell, u, changed = number of parameters differing from the reference).

if nargin < 1, stage = 1; end
root = fileparts(mfilename('fullpath'));
cfg = benchmark_config();
cfg.dimensions = [1500, 3000, 100000, 300000];
cfg.importRuns = [];
cfg.saveHistories = false;
cfg.timingRepeats = 1;
cfg.warmUp = true;
cfg.progressPerCase = true;
cfg.analysis.historyCases = {};
cfg.analysis.legendPlacement = struct();
cfg.analysis.referenceSolver = '';

reference = struct('initialStep', 'secant', 't', 0.95, 'rho', 0.5, 'sigma', 1e-4, ...
    'eta', '2^-k', 'stepMin', 1e-6, 'stepMax', 1e6, 'ell', 0.95, 'u', 1);
candidates = struct('name', {}, 'initialStep', {}, 't', {}, 'rho', {}, 'sigma', {}, ...
    'eta', {}, 'stepMin', {}, 'stepMax', {}, 'ell', {}, 'u', {}, 'changed', {});
solvers = struct('name', {}, 'fun', {}, 'enabled', {}, 'options', {});

switch stage
    case 1
        cfg.outputDirectory = fullfile(root, 'results_tuning2', 'stage1');
        bounds = [1e-6 1e6; 1e-10 1e10];
        etas = hybridplus_eta();
        for initialStep = {'secant', 'fd'}
            for t = [0.9 0.95 0.99]
                for rho = [0.1 0.3 0.5 0.7]
                    for sigma = [1e-2 1e-3 1e-4 1e-5]
                        for e = 1:numel(etas)
                            for b = 1:size(bounds, 1)
                                c = reference;
                                c.initialStep = initialStep{1};
                                c.t = t; c.rho = rho; c.sigma = sigma; c.eta = etas{e};
                                c.stepMin = bounds(b, 1); c.stepMax = bounds(b, 2);
                                c.ell = NaN; c.u = NaN;        % not used by B_k = I
                                add(sprintf('c%03d', numel(candidates) + 1), c, ...
                                    @restarted_hybridplus, false);
                            end
                        end
                    end
                end
            end
        end
    case 2
        if nargin < 2 || ~isstruct(stage1Choice)
            error('bm:config', 'Stage 2 needs the candidate selected in stage 1.');
        end
        cfg.outputDirectory = fullfile(root, 'results_tuning2', 'stage2');
        clipping = [0.99 1; 0.95 1; 0.92 1; 0.96 1.06];
        for i = 1:size(clipping, 1)
            c = stage1Choice;
            c.ell = clipping(i, 1); c.u = clipping(i, 2);
            add(sprintf('d%d', i), c, @ds_restarted_hybridplus, true);
        end
    otherwise
        error('bm:config', 'Unknown tuning stage %d.', stage);
end
cfg.solvers = solvers;
cfg.tuning = struct('stage', stage, 'tolFraction', 0.01, 'reference', reference, ...
    'candidates', candidates);

    function add(name, c, fun, withClipping)
        c.name = name;
        fields = {'initialStep', 't', 'rho', 'sigma', 'eta', 'stepMin', 'stepMax'};
        if withClipping, fields = [fields, {'ell', 'u'}]; end
        changed = 0;
        for f = 1:numel(fields)
            changed = changed + ~isequal(c.(fields{f}), reference.(fields{f}));
        end
        c.changed = changed;
        candidates(end+1) = orderfields(c, candidates);
        solvers(end+1) = struct('name', name, 'fun', fun, 'enabled', true, ...
            'options', hybridplus_options(c, withClipping));
    end
end
