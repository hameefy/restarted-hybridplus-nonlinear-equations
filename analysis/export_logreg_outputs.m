function export_logreg_outputs(cfg)
%EXPORT_LOGREG_OUTPUTS Regenerate the logistic regression tables and figures.
%
%   EXPORT_LOGREG_OUTPUTS(CFG) (CFG = LOGREG_CONFIG()) writes the tables of
%   GENERATE_LOGREG_TABLES, the performance profiles over all instances
%   (GENERATE_PERFORMANCE_PROFILES, subset "all") and the convergence
%   histories of cfg.analysis.historyCases. It never reruns a solver.

resultsDir = cfg.outputDirectory;
generate_logreg_tables(resultsDir, cfg);
generate_performance_profiles(resultsDir, cfg);
histDir = fullfile(resultsDir, 'histories');
figDir = fullfile(resultsDir, 'histories_plots');
if ~exist(figDir, 'dir'), mkdir(figDir); end
for i = 1:numel(cfg.analysis.historyCases)
    caseId = cfg.analysis.historyCases{i};
    if exist(fullfile(histDir, [caseId '.mat']), 'file')
        plot_convergence_history(resultsDir, caseId, {}, ...
            fullfile(figDir, ['history_' caseId '.pdf']));
    else
        warning('bm:analysis', 'No history saved for %s; plot skipped.', caseId);
    end
end
fprintf('Logistic regression tables and figures written to %s\n', resultsDir);
end
