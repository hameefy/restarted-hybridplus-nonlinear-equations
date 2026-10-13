function out = bm_merge_structs(a, b)
%BM_MERGE_STRUCTS Copy every field of B into A (B wins on common fields).
out = a;
names = fieldnames(b);
for i = 1:numel(names)
    out.(names{i}) = b.(names{i});
end
end
