function reused = bm_reuse_runs(cfg)
%BM_REUSE_RUNS Copy earlier runs into a new results folder before a run.
%
%   REUSED = BM_REUSE_RUNS(CFG) copies raw_runs.csv and histories/*.mat from
%   cfg.reuseRunsFrom into cfg.outputDirectory when cfg.reuseRunsFrom is set
%   and cfg.outputDirectory has no raw_runs.csv yet; the resume mechanism of
%   LOGREG_CONTROLLER then skips the copied (case, solver) pairs. Every case
%   id of the source must be a case of CFG, so that no foreign run enters
%   the tables. REUSED is true if the files were copied.

reused = false;
if ~isfield(cfg, 'reuseRunsFrom') || isempty(cfg.reuseRunsFrom), return; end
target = fullfile(cfg.outputDirectory, 'raw_runs.csv');
if exist(target, 'file'), return; end              % run already started
source = fullfile(cfg.reuseRunsFrom, 'raw_runs.csv');
if ~exist(source, 'file')
    error('bm:config', 'No raw_runs.csv in cfg.reuseRunsFrom = %s.', cfg.reuseRunsFrom);
end
S = load_benchmark_results(source);
unknown = setdiff(unique(S.case_id), string(case_ids(cfg)));
if ~isempty(unknown)
    error('bm:config', 'Runs of %s are not cases of this experiment: %s.', ...
        cfg.reuseRunsFrom, strjoin(unknown(1:min(5, end)), ', '));
end
if ~exist(cfg.outputDirectory, 'dir'), mkdir(cfg.outputDirectory); end
copyfile(source, target);
histSource = fullfile(cfg.reuseRunsFrom, 'histories');
if ~isempty(dir(fullfile(histSource, '*.mat')))
    histDir = fullfile(cfg.outputDirectory, 'histories');
    if ~exist(histDir, 'dir'), mkdir(histDir); end
    copyfile(fullfile(histSource, '*.mat'), histDir);
end
reused = true;
end

function ids = case_ids(cfg)
% Case ids of CFG as built by LOGREG_CONTROLLER (fixed lambdas, then 1/m;
% starts zero and/or rand01, rand02, ...).
tags = arrayfun(@(v) sprintf('lambda%.0e', v), cfg.lambdas, 'UniformOutput', false);
if isfield(cfg, 'lambdaPerSample') && cfg.lambdaPerSample
    tags{end+1} = 'lambda1overm';
end
starts = {''};
if isfield(cfg, 'starts') && ~isempty(cfg.starts) && strcmp(cfg.starts.rule, 'uniform')
    starts = arrayfun(@(j) sprintf('_rand%02d', j), 1:cfg.starts.count, 'UniformOutput', false);
    if isfield(cfg.starts, 'includeZero') && cfg.starts.includeZero
        starts = [{'_zero'}, starts];
    end
end
ids = {};
for d = 1:numel(cfg.datasets)
    for t = 1:numel(tags)
        for j = 1:numel(starts)
            ids{end+1} = sprintf('LR_%s_%s%s', cfg.datasets(d).name, tags{t}, starts{j}); %#ok<AGROW>
        end
    end
end
end
