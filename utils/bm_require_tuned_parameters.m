function bm_require_tuned_parameters(P, selectionFile)
%BM_REQUIRE_TUNED_PARAMETERS Refuse to start a rerun with untuned parameters.
%
%   BM_REQUIRE_TUNED_PARAMETERS() raises an error with identifier
%   'bm:config' unless HYBRIDPLUS_PARAMETERS holds the values of the second
%   tuning round (P.round = 'round2') and they agree with
%   results_tuning2/selected_parameters.mat written by RUN_TUNING.
%   BM_REQUIRE_TUNED_PARAMETERS(P, SELECTIONFILE) checks the given values
%   and file instead (used by RUN_SELF_CHECKS).
%   MAIN_RUN_BENCHMARKS, RUN_SENSITIVITY and RUN_LOGREG_BENCHMARKS call it
%   before any run, so that the reruns cannot start by mistake with the
%   first-round values.

if nargin < 1 || isempty(P)
    P = hybridplus_parameters();
end
if nargin < 2 || isempty(selectionFile)
    root = fileparts(fileparts(mfilename('fullpath')));
    selectionFile = fullfile(root, 'results_tuning2', 'selected_parameters.mat');
end
if ~strcmp(P.round, 'round2')
    error('bm:config', ['hybridplus_parameters.m still holds the first-round values ', ...
        '(round = ''%s''). Run RUN_TUNING, copy the values of ', ...
        'results_tuning2/selected_parameters.txt into hybridplus_parameters.m and set ', ...
        'P.round = ''round2'' before this rerun.'], P.round);
end
if ~exist(selectionFile, 'file')
    error('bm:config', 'Tuning record not found: %s. Run RUN_TUNING first.', selectionFile);
end
S = load(selectionFile, 'selection');
sel = S.selection;
fields = {'initialStep', 't', 'sigma', 'rho', 'eta', 'stepMin', 'stepMax', 'ell', 'u'};
differ = fields(~cellfun(@(f) isequal(P.(f), sel.(f)), fields));
if ~isempty(differ)
    error('bm:config', ['hybridplus_parameters.m differs from the tuning record %s ', ...
        'in: %s.'], selectionFile, strjoin(differ, ', '));
end
end
