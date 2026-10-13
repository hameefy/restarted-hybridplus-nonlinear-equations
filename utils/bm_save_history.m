function bm_save_history(file, caseHistory)
%BM_SAVE_HISTORY Save per-solver histories of one case, merging with a file.
%
%   BM_SAVE_HISTORY(FILE, CASEHISTORY) stores CASEHISTORY (a structure with
%   one field per solver) in FILE. If FILE exists (resumed run), its
%   solvers are kept and the new ones are added or replaced.
if exist(file, 'file')
    old = load(file, 'caseHistory');
    names = fieldnames(caseHistory);
    for i = 1:numel(names)
        old.caseHistory.(names{i}) = caseHistory.(names{i});
    end
    caseHistory = old.caseHistory;
end
save(file, 'caseHistory');
end
