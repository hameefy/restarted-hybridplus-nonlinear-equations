function nImported = bm_import_runs(cfg)
%BM_IMPORT_RUNS Copy runs of unchanged solvers from an earlier results folder.
%
%   N = BM_IMPORT_RUNS(CFG) appends to <cfg.outputDirectory>/raw_runs.csv the
%   rows of every solver listed in cfg.importRuns.solvers found in
%   cfg.importRuns.sourceFile, and merges their histories from the
%   source's histories/ folder. Use it only for a solver whose code,
%   problems, starts and protocol are unchanged since the earlier run (for
%   gnbfgs this was checked against the git history before it was set up).
%
%   * Rows already present in the target (same case_id and solver) are
%     skipped, so the call is idempotent and can precede or follow a run.
%   * Imported rows get new run_ids after those already in the target; their
%     original timestamps are kept and their message starts with
%     "[imported from <source>] ".
%   * The protocol of the source must have the same tolerance and budgets
%     (checked row by row against cfg.protocol); otherwise an error is
%     raised and nothing is written.
%   * A note is written to <cfg.outputDirectory>/imported_runs.txt.
%   Returns the number of rows imported. Without cfg.importRuns (or with an
%   empty solver list) nothing happens.

nImported = 0;
if ~isfield(cfg, 'importRuns') || isempty(cfg.importRuns) || isempty(cfg.importRuns.solvers)
    return;
end
src = cfg.importRuns.sourceFile;
if ~exist(src, 'file')
    error('bm:io', 'Source of imported runs not found: %s', src);
end
S = load_benchmark_results(src);
S = S(ismember(S.solver, string(cfg.importRuns.solvers)), :);
bad = S.tolerance ~= cfg.protocol.tolerance | ...
    S.max_iterations ~= cfg.protocol.maxIterations | ...
    S.max_function_evaluations ~= cfg.protocol.maxFunctionEvaluations;
if any(bad)
    error('bm:config', ['%d imported row(s) were run with a different tolerance or ', ...
        'budget than cfg.protocol; import refused.'], sum(bad));
end

outDir = cfg.outputDirectory;
if ~exist(outDir, 'dir'), mkdir(outDir); end
rawFile = fullfile(outDir, 'raw_runs.csv');
[fid, done, runId] = bm_raw_log('open', rawFile, true);
cleanup = onCleanup(@() fclose(fid));
srcHist = fullfile(fileparts(src), 'histories');
dstHist = fullfile(outDir, 'histories');
if cfg.saveHistories && ~exist(dstHist, 'dir'), mkdir(dstHist); end
columns = bm_raw_log('columns');
for r = 1:height(S)
    if isKey(done, char(S.case_id(r) + "|" + S.solver(r))), continue; end
    runId = runId + 1;
    row = cell(1, numel(columns));
    for c = 1:numel(columns)
        v = S.(columns{c})(r);
        if isstring(v), v = char(v); end
        if islogical(v), v = double(v); end
        row{c} = v;
    end
    row{1} = runId;
    row{strcmp(columns, 'message')} = sprintf('[imported from %s] %s', src, ...
        char(S.message(r)));
    bm_raw_log('write', fid, row);
    nImported = nImported + 1;
    if cfg.saveHistories
        file = fullfile(srcHist, [char(S.case_id(r)) '.mat']);
        if exist(file, 'file')
            old = load(file, 'caseHistory');
            name = char(S.solver(r));
            if isfield(old.caseHistory, name)
                bm_save_history(fullfile(dstHist, [char(S.case_id(r)) '.mat']), ...
                    struct(name, old.caseHistory.(name)));
            end
        end
    end
end
clear cleanup

note = fopen(fullfile(outDir, 'imported_runs.txt'), 'a');
if note >= 0
    fprintf(note, '%s: imported %d run(s) of %s from %s (unchanged code, problems, starts and protocol; timings are from that earlier session).\n', ...
        char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), nImported, ...
        strjoin(cfg.importRuns.solvers, ', '), src);
    fclose(note);
end
end
