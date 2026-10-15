function [best, R] = select_tuning_candidate(T, candidates, tolFraction)
%SELECT_TUNING_CANDIDATE Selection rule of the second tuning round.
%
%   [BEST, R] = SELECT_TUNING_CANDIDATE(T, CANDIDATES, TOLFRACTION) applies
%   to the runs T (LOAD_BENCHMARK_RESULTS) of the candidates CANDIDATES
%   (struct array with at least the fields name and changed; see
%   TUNING_CONFIG) the rule fixed by the authors on 15 Oct 2026, before any
%   tuning run:
%     1. Let N be the number of training cases, S_c the number of cases
%        solved by candidate c and S* = max_c S_c. Keep the set A of
%        candidates with S_c >= S* - floor(TOLFRACTION * N)
%        (TOLFRACTION = 0.01: within 1% of the best number solved).
%     2. Within A, minimise the total number of residual evaluations over
%        the training cases solved by EVERY member of A.
%     3. Remaining ties: the fewest parameters changed from the reference
%        values (field changed); then the first candidate in grid order.
%   Every candidate must have been run on the same N cases, otherwise an
%   error is raised (incomplete tuning run).
%
%   BEST is the index of the selected candidate in CANDIDATES. R is a table
%   with one row per candidate: the fields of CANDIDATES, solved,
%   in_tolerance_set, common_cases, evaluations_on_common and rank (1 =
%   selected; NaN outside the set A), sorted by rank.

names = string({candidates.name});
T = T(ismember(T.solver, names), :);
caseIds = unique(T.case_id);
N = numel(caseIds);
C = numel(candidates);
solved = false(N, C);
evals = NaN(N, C);
for c = 1:C
    rows = T(T.solver == names(c), :);
    if height(rows) ~= N || numel(unique(rows.case_id)) ~= N
        error('bm:analysis', ['Candidate %s has %d run(s) on %d distinct case(s); ', ...
            'expected %d. Complete the tuning run first.'], names(c), height(rows), ...
            numel(unique(rows.case_id)), N);
    end
    [~, i] = ismember(rows.case_id, caseIds);
    solved(i, c) = rows.success;
    evals(i, c) = rows.function_evaluations;
end
S = sum(solved, 1);
slack = floor(tolFraction * N);
inA = S >= max(S) - slack;
common = all(solved(:, inA), 2);
if ~any(common)
    error('bm:analysis', 'No training case is solved by every candidate of the set A.');
end
cost = NaN(1, C);
cost(inA) = sum(evals(common, inA), 1);

idx = find(inA);
key = [cost(idx)', [candidates(idx).changed]', idx'];
[~, order] = sortrows(key);
rank = NaN(1, C);
rank(idx(order)) = 1:numel(idx);
best = idx(order(1));

R = struct2table(candidates(:), 'AsArray', true);
for v = R.Properties.VariableNames                % text fields as cell columns
    if ischar(R.(v{1})), R.(v{1}) = cellstr(R.(v{1})); end
end
R.solved = S(:);
R.in_tolerance_set = inA(:);
R.common_cases = repmat(sum(common), C, 1);
R.evaluations_on_common = cost(:);
R.rank = rank(:);
R.training_cases = repmat(N, C, 1);
R.tolerance_slack = repmat(slack, C, 1);
R = sortrows(R, {'rank', 'solved'}, {'ascend', 'descend'}, 'MissingPlacement', 'last');
end
