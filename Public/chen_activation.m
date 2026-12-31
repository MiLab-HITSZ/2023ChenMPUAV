function n = chen_activation(obj,partyRanks,nParties)
% Select the shortest prefix covering over 99% of each party's front.
% A constant objective imposes no coverage constraint. An empty front covers none.
    L = size(obj,1);
    assert(L>=4,'MPIA requires at least four distinct candidates');
    assert(size(partyRanks,1)==L && size(partyRanks,2)==nParties);
    assert(all(isfinite(obj(:))) && mod(size(obj,2),nParties)==0);
    if any(obj(:)>1e7)
        n = min(50,L);
        return
    end
    width = size(obj,2)/nParties;
    sizes = unique(min(L,20:10:70));
    for j=1:nParties
        cols = (j-1)*width+(1:width);
        fr = obj(partyRanks(:,j)==min(partyRanks(:,j)),cols);
        span(j,:) = max(fr,[],1)-min(fr,[],1);
    end
    for k=1:numel(sizes)
        n=sizes(k);
        coverage=1;
        for j=1:nParties
            cols = (j-1)*width+(1:width);
            p=partyRanks(1:n,j);
            A=obj(find(p==min(partyRanks(:,j))),cols);
            if isempty(A), coverage=0; break; end
            delta=max(A,[],1)-min(A,[],1);
            ok=span(j,:)>0;
            if any(ok)
                coverage=min(coverage,min(delta(ok)./span(j,ok)));
            end
        end
        if coverage>0.99, return; end
    end
    n=sizes(end);
end
