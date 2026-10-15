function selection = run_tuning(overrides)
%RUN_TUNING Second tuning round of restarted hybridplus (stages 1 and 2).
%
%   SELECTION = RUN_TUNING() runs, with the repository folder as the
%   current folder,
%     stage 1  restarted hybridplus, 576 parameter combinations
%              (TUNING_CONFIG(1)) on the training set (P1-P15, all starts,
%              n in {1500, 3000, 100000, 300000}; 596 cases)
%              -> results_tuning2/stage1/
%     stage 2  diagonally scaled restarted hybridplus with the stage-1
%              parameters and four compatible clipping intervals
%              (TUNING_CONFIG(2, ...)) on the same training set
%              -> results_tuning2/stage2/
%   and applies after each stage the selection rule fixed before any run
%   (SELECT_TUNING_CANDIDATE). Interrupted runs resume automatically: call
%   RUN_TUNING again. The test dimensions of BENCHMARK_CONFIG are not used.
%
%   Outputs in results_tuning2/:
%     stage1/, stage2/              raw_runs.csv, protocol.txt, ...
%     stage1_ranking.csv, stage2_ranking.csv   every candidate: parameters,
%                                   solved, set A, evaluations on the common
%                                   cases, rank
%     tuning_report.txt             the selection, step by step
%     selected_parameters.mat/.txt  the selected values (SELECTION)
%   Afterwards, copy the values of selected_parameters.txt into
%   HYBRIDPLUS_PARAMETERS, set P.round = 'round2', run RUN_SELF_CHECKS, and
%   then the reruns (MAIN_RUN_BENCHMARKS, RUN_LOGREG_BENCHMARKS,
%   RUN_SENSITIVITY), which check the copy with BM_REQUIRE_TUNED_PARAMETERS.
%
%   RUN_TUNING(OVERRIDES) exists only for RUN_SELF_CHECKS: OVERRIDES may set
%   dimensions, problemIds, startIds, candidates (indices kept in stage 1)
%   and outputDirectory (replaces results_tuning2). Do not use it for the
%   study itself.

setup_paths();
if nargin < 1, overrides = struct(); end

cfg1 = apply_overrides(tuning_config(1), overrides, 'stage1');
outRoot = fileparts(cfg1.outputDirectory);
fprintf('Tuning stage 1: %d candidates on %d dimension(s) -> %s\n', ...
    numel(cfg1.solvers), numel(cfg1.dimensions), cfg1.outputDirectory);
write_protocol(cfg1);
raw1 = benchmark_controller(cfg1);
[b1, R1] = select_tuning_candidate(load_benchmark_results(raw1), ...
    cfg1.tuning.candidates, cfg1.tuning.tolFraction);
writetable(R1, fullfile(outRoot, 'stage1_ranking.csv'));
choice1 = cfg1.tuning.candidates(b1);

cfg2 = apply_overrides(tuning_config(2, choice1), overrides, 'stage2');
fprintf('Tuning stage 2: %d clipping intervals -> %s\n', numel(cfg2.solvers), ...
    cfg2.outputDirectory);
write_protocol(cfg2);
raw2 = benchmark_controller(cfg2);
[b2, R2] = select_tuning_candidate(load_benchmark_results(raw2), ...
    cfg2.tuning.candidates, cfg2.tuning.tolFraction);
writetable(R2, fullfile(outRoot, 'stage2_ranking.csv'));
choice2 = cfg2.tuning.candidates(b2);

selection = struct('round', 'round2', 'initialStep', choice2.initialStep, ...
    't', choice2.t, 'sigma', choice2.sigma, 'rho', choice2.rho, 'eta', choice2.eta, ...
    'stepMin', choice2.stepMin, 'stepMax', choice2.stepMax, 'ell', choice2.ell, ...
    'u', choice2.u, 'stage1Candidate', choice1.name, 'stage2Candidate', choice2.name, ...
    'trainingDimensions', cfg1.dimensions, ...
    'created', char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')));
save(fullfile(outRoot, 'selected_parameters.mat'), 'selection');
write_selection_text(fullfile(outRoot, 'selected_parameters.txt'), selection);
write_report(fullfile(outRoot, 'tuning_report.txt'), cfg1, R1, cfg2, R2, selection);
fprintf('Selected: %s (stage 1), %s (stage 2). See %s.\n', choice1.name, ...
    choice2.name, fullfile(outRoot, 'tuning_report.txt'));
end

% ======================================================================
function cfg = apply_overrides(cfg, o, stageFolder)
for f = {'dimensions', 'problemIds', 'startIds'}
    if isfield(o, f{1}), cfg.(f{1}) = o.(f{1}); end
end
if isfield(o, 'candidates') && cfg.tuning.stage == 1
    cfg.solvers = cfg.solvers(o.candidates);
    cfg.tuning.candidates = cfg.tuning.candidates(o.candidates);
end
if isfield(o, 'outputDirectory')
    cfg.outputDirectory = fullfile(o.outputDirectory, stageFolder);
end
if isfield(o, 'verbose'), cfg.verbose = o.verbose; cfg.progressPerCase = o.verbose; end
end

function write_selection_text(file, s)
fid = fopen(file, 'w');
if fid < 0, error('bm:io', 'Cannot write %s.', file); end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '%% Selected by RUN_TUNING on %s (training dimensions %s).\n', s.created, ...
    mat2str(s.trainingDimensions));
fprintf(fid, '%% Copy these lines into hybridplus_parameters.m.\n');
fprintf(fid, 'P.round = ''round2'';\n');
fprintf(fid, 'P.initialStep = ''%s'';\n', s.initialStep);
fprintf(fid, 'P.t = %.17g;\n', s.t);
fprintf(fid, 'P.sigma = %.17g;\n', s.sigma);
fprintf(fid, 'P.rho = %.17g;\n', s.rho);
fprintf(fid, 'P.eta = ''%s'';\n', s.eta);
fprintf(fid, 'P.stepMin = %.17g;\n', s.stepMin);
fprintf(fid, 'P.stepMax = %.17g;\n', s.stepMax);
fprintf(fid, 'P.ell = %.17g;\n', s.ell);
fprintf(fid, 'P.u = %.17g;\n', s.u);
end

function write_report(file, cfg1, R1, cfg2, R2, s)
fid = fopen(file, 'w');
if fid < 0, error('bm:io', 'Cannot write %s.', file); end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, 'Second tuning round of restarted hybridplus\n');
fprintf(fid, 'Generated: %s\n', s.created);
fprintf(fid, 'Training set: P%s, starts %s, n = %s\n', mat2str(cfg1.problemIds), ...
    mat2str(cfg1.startIds), mat2str(cfg1.dimensions));
fprintf(fid, ['Rule (fixed before any run): keep the candidates within floor(%.2f N) ', ...
    'solved cases of the best; among them, the fewest residual evaluations on the ', ...
    'cases solved by all of them; then the fewest changes from the first-round ', ...
    'values; then grid order.\n'], cfg1.tuning.tolFraction);
stages = {cfg1, R1; cfg2, R2};
for k = 1:2
    R = stages{k, 2};
    fprintf(fid, '\n[Stage %d] %d candidates, N = %d training cases\n', k, height(R), ...
        R.training_cases(1));
    fprintf(fid, 'Best number solved S* = %d; slack = %d; set A: %d candidate(s); ', ...
        max(R.solved), R.tolerance_slack(1), sum(R.in_tolerance_set));
    fprintf(fid, 'cases solved by all of A: %d\n', R.common_cases(1));
    fprintf(fid, '%-6s %-7s %5s %5s %7s %-10s %-14s %6s %10s %7s %4s\n', 'rank', ...
        'name', 't', 'rho', 'sigma', 'eta', 'step bounds', 'solved', 'evals(A)', ...
        '[ell,u]', 'chg');
    shown = min(height(R), 15);
    for i = 1:shown
        fprintf(fid, '%-6s %-7s %5.2f %5.2f %7.0e %-10s [%g, %g] %6d %10s %7s %4d   %s\n', ...
            num2str(R.rank(i)), R.name{i}, R.t(i), R.rho(i), R.sigma(i), R.eta{i}, ...
            R.stepMin(i), R.stepMax(i), R.solved(i), num2str(R.evaluations_on_common(i)), ...
            sprintf('[%g,%g]', R.ell(i), R.u(i)), R.changed(i), R.initialStep{i});
    end
    if height(R) > shown
        fprintf(fid, '... (%d more; see stage%d_ranking.csv)\n', height(R) - shown, k);
    end
end
fprintf(fid, '\nSelected: initialStep = %s, t = %g, rho = %g, sigma = %g, eta_k = %s, ', ...
    s.initialStep, s.t, s.rho, s.sigma, s.eta);
fprintf(fid, '[stepMin, stepMax] = [%g, %g], [ell, u] = [%g, %g]\n', s.stepMin, ...
    s.stepMax, s.ell, s.u);
end
