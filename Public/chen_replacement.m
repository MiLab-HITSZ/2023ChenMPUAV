function rp=chen_replacement(sourceFlags,uniqueIndices,selected)
% sourceFlags refers to the pre-sort population. selected refers to unique rows.
    assert(numel(uniqueIndices)==numel(selected) && all(uniqueIndices<=numel(sourceFlags)));
    flags=sourceFlags(uniqueIndices);
    assert(all(sourceFlags==0 | sourceFlags==1));
    denom=sum(sourceFlags);
    if denom==0
        rp=0;
    else
        rp=1-sum(flags(logical(selected)))/denom;
    end
end
