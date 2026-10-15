function nImported = bm_import_runs(cfg)
%BM_IMPORT_RUNS Copy runs of unchanged solvers from earlier results folders.
%
%   N = BM_IMPORT_RUNS(CFG) appends to <cfg.outputDirectory>/raw_runs.csv,
%   for every element of the struct array cfg.importRuns, the rows of the
%   solvers listed in cfg.importRuns(i).solvers found in
%   cfg.importRuns(i).sourceFile, and merges their histories from the
%   source's histories/ folder. Use it only for a solver whose code,
%   problems, starts and protocol are unchanged since the earlier run.
%
%   * Rows already present in the target (same case_id and solver) are
%     skipped, so the call is idempotent and can precede or follow a run.
%   * Imported rows get new run_ids after those already in the target; their
%     original timestamps are kept and their message starts with
%     "[imported from <source>] ".
%   * The budgets of the source rows must equal those of cfg.protocol, and,
%     when cfg.protocol.tolerance is a number, so must their tolerance;
%     otherwise an error is raised and nothing is written. When the
%     tolerance is NaN (logistic regression: relative tolerance, set per
%     instance by LOGREG_CONTROLLER), the caller must compare the imported
%     tolerances with instances.csv (RUN_LOGREG_BENCHMARKS does).
%   * A note is written to <cfg.outputDirectory>/imported_runs.txt.
%   Returns the number of rows imported. Without cfg.importRuns (or with
%   empty solver lists) nothing happens.

nImported = 0;
if ~isfield(cfg, 'importRuns') || isempty(cfg.importRuns)
    return;
end
sources = cell(1, numel(cfg.importRuns));
for i = 1:numel(cfg.importRuns)          % check every source before writing
    spec = cfg.importRuns(i);
    if isempty(spec.solvers), continue; end
    if ~exist(spec.sourceFile, 'file')
        error('bm:io', 'Source of imported runs not found: %s', spec.sourceFile);
    end
    S = load_benchmark_results(spec.sourceFile);
    S = S(ismember(S.solver, string(spec.solvers)), :);
    missing = setdiff(string(spec.solvers), unique(S.solver));
    if ~isempty(missing)
        error('bm:io', 'No runs of %s in %s.', strjoin(missing, ', '), spec.sourceFile);
    end
    bad = S.max_iterations ~= cfg.protocol.maxIterations | ...
        S.max_function_evaluations ~= cfg.protocol.maxFunctionEvaluations;
    if ~isnan(cfg.protocol.tolerance)
        bad = bad | S.tolerance ~= cfg.protocol.tolerance;
    end
    if any(bad)
        error('bm:config', ['%d row(s) in %s were run with a different tolerance or ', ...
            'budget than cfg.protocol; import refused.'], sum(bad), spec.sourceFile);
    end
    sources{i} = S;
end

outDir = cfg.outputDirectory;
if ~exist(outDir, 'dir'), mkdir(outDir); end
rawFile = fullfile(outDir, 'raw_runs.csv');
dstHist = fullfile(outDir, 'histories');
if cfg.saveHistories && ~exist(dstHist, 'dir'), mkdir(dstHist); end
columns = bm_raw_log('columns');
for i = 1:numel(cfg.importRuns)
    S = sources{i};
    if isempty(S), continue; end
    src = cfg.importRuns(i).sourceFile;
    [fid, done, runId] = bm_raw_log('open', rawFile, true);
    cleanup = onCleanup(@() fclose(fid));
    srcHist = fullfile(fileparts(src), 'histories');
    count = 0;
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
        count = count + 1;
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
    nImported = nImported + count;
    note = fopen(fullfile(outDir, 'imported_runs.txt'), 'a');
    if note >= 0
        fprintf(note, ['%s: imported %d run(s) of %s from %s (unchanged code, ', ...
            'problems, starts and protocol; timings are from that earlier session).\n'], ...
            char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')), count, ...
            strjoin(cfg.importRuns(i).solvers, ', '), src);
        fclose(note);
    end
end
end
