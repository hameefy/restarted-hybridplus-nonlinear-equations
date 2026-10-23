%MAKE_PAPER_FIGURES Main-text performance profiles from the existing results.
%
%   Reads results_main_tuned/raw_runs.csv (no solver is run) and writes the
%   profiles of the main text to results_main_tuned/paper_profiles/:
%       profile_<general|spd>_<iterations|function_evaluations|elapsed_seconds>.pdf/.png/.csv
%   (and the n <= 11500 subsets). Decision of the authors (23 Oct 2026):
%   the main text shows restarted hybridplus (B_k = I) and the three
%   reference methods only; the diagonally scaled method is reported in the
%   supplementary material. The ratios are taken over these four solvers,
%   so the profile values differ from those in results_main_tuned/profiles/,
%   which include the scaled method.
%   With the repository folder as the current folder:
%       make_paper_figures

setup_paths();
cfg = benchmark_config();
cfg.analysis.profileSolvers = {'restarted_hybridplus', 'dfsane', 'dprpplus', 'gnbfgs'};
cfg.analysis.displayNames = struct('restarted_hybridplus', 'restarted hybridplus', ...
    'dfsane', 'DF-SANE', 'dprpplus', 'dprpplus', 'gnbfgs', 'gnbfgs');
cfg.analysis.profileDirectory = fullfile(cfg.outputDirectory, 'paper_profiles');
generate_performance_profiles(cfg.outputDirectory, cfg);
fprintf('Profiles written to %s\n', cfg.analysis.profileDirectory);
