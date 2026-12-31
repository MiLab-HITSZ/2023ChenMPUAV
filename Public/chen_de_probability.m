function p=chen_de_probability()
% The public experiments disable DE in BPHEIA. Keep that explicit in this comparison.
% A different probability defines a different experiment and needs a separate output folder.
    p = 0;
    assert(isscalar(p) && isfinite(p) && p>=0 && p<=1);
end
