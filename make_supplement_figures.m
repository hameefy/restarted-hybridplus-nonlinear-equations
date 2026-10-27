%MAKE_SUPPLEMENT_FIGURES Performance profiles of the supplement from the existing results.
%
%   Reads results_logreg_sweep/raw_runs.csv (no solver is run) and writes the
%   profiles of the eleven smaller logistic regression data sets to
%   results_logreg_sweep/supplement_profiles/:
%       profile_<all|logreg_capped>_<iterations|function_evaluations|elapsed_seconds>.pdf/.png/.csv
%   The solvers are those of the table of the paper (restarted hybridplus,
%   DF-SANE, dprpplus, gnbfgs and L-BFGS), with the names used in the paper
%   (decision of the authors, 27 Oct 2026). The ratios are taken over these
%   five solvers, so the profile values differ from those in
%   results_logreg_sweep/profiles/, which include the scaled method.
%   The iteration profiles of the main test set are those of
%   MAKE_PAPER_FIGURES (results_main_tuned/paper_profiles/).
%   With the repository folder as the current folder:
%       make_supplement_figures

setup_paths();
cfg = logreg_sweep_config();
cfg.analysis.profileSolvers = {'restarted_hybridplus', 'dfsane', 'dprpplus', 'gnbfgs', 'lbfgs'};
cfg.analysis.displayNames = struct('restarted_hybridplus', 'restarted hybridplus', ...
    'dfsane', 'DF-SANE', 'dprpplus', 'dprpplus', 'gnbfgs', 'gnbfgs', 'lbfgs', 'L-BFGS');
cfg.analysis.profileDirectory = fullfile(cfg.outputDirectory, 'supplement_profiles');
generate_performance_profiles(cfg.outputDirectory, cfg);
fprintf('Profiles written to %s\n', cfg.analysis.profileDirectory);
