function write_protocol(cfg)
%WRITE_PROTOCOL Record environment and every setting of the run.
%
%   WRITE_PROTOCOL(CFG) writes <cfg.outputDirectory>/protocol.txt and
%   <cfg.outputDirectory>/config_snapshot.mat. Call it immediately before
%   BENCHMARK_CONTROLLER so that the recorded environment is the one used.
%   If protocol.txt already exists (resumed run), a timestamped copy is
%   written instead of overwriting it.

outDir = cfg.outputDirectory;
if ~exist(outDir, 'dir'), mkdir(outDir); end
file = fullfile(outDir, 'protocol.txt');
if exist(file, 'file')
    file = fullfile(outDir, sprintf('protocol_%s.txt', ...
        char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
end
fid = fopen(file, 'w');
if fid < 0, error('bm:io', 'Cannot write %s.', file); end
cleanup = onCleanup(@() fclose(fid));

fprintf(fid, 'Restarted hybridplus benchmark protocol\n');
fprintf(fid, 'Generated: %s\n', char(datetime('now')));
fprintf(fid, 'MATLAB: %s\n', version);
fprintf(fid, 'Computer: %s\n', computer);
fprintf(fid, 'Operating system: %s\n', system_description());
fprintf(fid, 'CPU cores (physical, MATLAB): %d\n', feature('numcores'));
fprintf(fid, 'maxNumCompThreads: %d\n', maxNumCompThreads);
fprintf(fid, 'CPU: %s\n', cpu_description());
fprintf(fid, '\n[Suite]\n');
if isfield(cfg, 'datasets')                       % LOGREG_CONFIG
    if isfield(cfg, 'starts') && ~isempty(cfg.starts) && strcmp(cfg.starts.rule, 'uniform')
        fprintf(fid, ['l2-regularised logistic regression, F = grad phi; %d starts per data set, ', ...
            'x0 = %g * rand(n, 1) drawn in order from RandStream(''mt19937ar'', ''Seed'', %d + d) ', ...
            'for the d-th data set (same starts for every lambda and solver)\n'], ...
            cfg.starts.count, cfg.starts.scale, cfg.starts.seed);
        if isfield(cfg.starts, 'includeZero') && cfg.starts.includeZero
            fprintf(fid, 'x0 = 0 added before the random starts (start "zero")\n');
        end
    else
        fprintf(fid, 'l2-regularised logistic regression, F = grad phi, x0 = 0\n');
    end
    fprintf(fid, 'Data directory: %s\n', cfg.dataDirectory);
    for d = 1:numel(cfg.datasets)
        rule = 'two-class';
        if isfield(cfg.datasets(d), 'labelRule') && ~isempty(cfg.datasets(d).labelRule)
            rule = cfg.datasets(d).labelRule;
        end
        fprintf(fid, 'Data set %s: file %s (LIBSVM %s), label rule %s\n', cfg.datasets(d).name, ...
            cfg.datasets(d).file, cfg.datasets(d).source, rule);
    end
    fprintf(fid, 'lambda: %s\n', mat2str(cfg.lambdas));
    if isfield(cfg, 'lambdaPerSample') && cfg.lambdaPerSample
        fprintf(fid, 'lambda = 1/m added for every data set (m = number of samples)\n');
    end
    if isfield(cfg, 'reuseRunsFrom') && ~isempty(cfg.reuseRunsFrom)
        fprintf(fid, 'Runs reused (copied, not rerun) from: %s\n', cfg.reuseRunsFrom);
    end
    fprintf(fid, 'Intercept column (regularised): %d\n', cfg.addIntercept);
    fprintf(fid, '\n[Protocol, identical for all solvers]\n');
    if isfield(cfg, 'absoluteTolerance') && ~isempty(cfg.absoluteTolerance)
        fprintf(fid, 'Success iff ||F(x_k)||_2 <= %g\n', cfg.absoluteTolerance);
    else
        fprintf(fid, 'Success iff ||F(x_k)||_2 <= %g * ||F(x_0)||_2\n', cfg.relativeTolerance);
    end
else
    fprintf(fid, 'Dimensions: %s\n', mat2str(cfg.dimensions));
    fprintf(fid, 'Problems: %s\n', mat2str(cfg.problemIds));
    fprintf(fid, 'Starts: %s (guess8 excluded for P02)\n', mat2str(cfg.startIds));
    fprintf(fid, 'Random starts: RandStream(''mt19937ar'', ''Seed'', %d + n); guess9 then guess10\n', cfg.seed);
    fprintf(fid, '\n[Protocol, identical for all solvers]\n');
    fprintf(fid, 'Success iff ||F(x_k)||_2 <= %g\n', cfg.protocol.tolerance);
end
fprintf(fid, 'Max iterations: %d; max residual evaluations: %d\n', ...
    cfg.protocol.maxIterations, cfg.protocol.maxFunctionEvaluations);
fprintf(fid, 'Every call of F counts (initial point, rejected trials, probes).\n');
fprintf(fid, 'Timing: tic/toc wall time and cputime of the solver call; repeats = %d (median); warm-up = %d\n', ...
    cfg.timingRepeats, cfg.warmUp);
fprintf(fid, '\n[Solvers]\n');
for s = 1:numel(cfg.solvers)
    fprintf(fid, '%s (enabled = %d): %s\n', cfg.solvers(s).name, ...
        cfg.solvers(s).enabled, func2str(cfg.solvers(s).fun));
    if isfield(cfg.solvers(s), 'instanceOptions') && ~isempty(cfg.solvers(s).instanceOptions)
        fprintf(fid, '    per-instance options = %s\n', func2str(cfg.solvers(s).instanceOptions));
    end
    names = fieldnames(cfg.solvers(s).options);
    for i = 1:numel(names)
        v = cfg.solvers(s).options.(names{i});
        if isa(v, 'function_handle')
            v = func2str(v);
        else
            v = num2str(v, 16);
        end
        fprintf(fid, '    %s = %s\n', names{i}, v);
    end
end
if isfield(cfg, 'tuning')                          % TUNING_CONFIG
    fprintf(fid, '\n[Tuning]\n');
    fprintf(fid, 'Stage %d: %d candidates; selection rule SELECT_TUNING_CANDIDATE with tolFraction = %g\n', ...
        cfg.tuning.stage, numel(cfg.tuning.candidates), cfg.tuning.tolFraction);
end
fprintf(fid, '\n[Analysis]\n');
fprintf(fid, 'Profile metrics: %s\n', strjoin(cfg.analysis.metrics, ', '));
floors = cfg.analysis.metricFloor;
names = fieldnames(floors);
for i = 1:numel(names)
    fprintf(fid, 'Cost floor %s = %g\n', names{i}, floors.(names{i}));
end
fprintf(fid, 'Failures and missing runs have ratio Inf; every case stays in the denominator.\n');

save(fullfile(outDir, 'config_snapshot.mat'), 'cfg');
end

function s = system_description()
if ispc
    [~, s] = system('ver');
elseif ismac
    [~, s] = system('sw_vers -productVersion');
else
    [~, s] = system('uname -srm');
end
s = strtrim(s);
end

function s = cpu_description()
s = 'unknown';
try
    if ispc
        [status, out] = system('wmic cpu get name');
        if status == 0
            lines = strtrim(splitlines(string(out)));
            lines = lines(lines ~= "" & lines ~= "Name");
            if ~isempty(lines), s = char(lines(1)); end
        end
    elseif ismac
        [~, out] = system('sysctl -n machdep.cpu.brand_string');
        s = strtrim(out);
    else
        [~, out] = system('grep -m1 "model name" /proc/cpuinfo');
        s = strtrim(out);
    end
catch
    s = 'unknown';
end
end
