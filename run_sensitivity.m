%RUN_SENSITIVITY One-factor-at-a-time sensitivity study (see SENSITIVITY_CONFIG).
%
%   With the repository folder as the current folder:
%       run_self_checks      % must print "All self checks passed."
%       run_sensitivity      % 25 variants on the full suite -> results_sensitivity/
%   Interrupted runs resume automatically. Histories are not stored.
%   Afterwards, the tables and profiles can be regenerated without rerunning:
%       setup_paths; cfg = sensitivity_config();
%       generate_sensitivity_report(cfg.outputDirectory, cfg)

setup_paths();
cfg = sensitivity_config();
fprintf('Output directory: %s\n', cfg.outputDirectory);
fprintf('Variants (%d): %s\n', numel(cfg.solvers), strjoin({cfg.solvers.name}, ', '));
write_protocol(cfg);
benchmark_controller(cfg);
generate_sensitivity_report(cfg.outputDirectory, cfg);
fprintf('Sensitivity tables and profiles written to %s\n', ...
    fullfile(cfg.outputDirectory, 'sensitivity'));
