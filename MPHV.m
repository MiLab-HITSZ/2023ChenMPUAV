function result=MPHV(Population,optimum,DM)
[~,M]=size(Population);
values=zeros(1,DM);
    for i=1:DM
        values(i)=HV(Population(:,(i-1)*(M/DM)+1:i*(M/DM)),optimum(:,(i-1)*(M/DM)+1:i*(M/DM)));
    end
result=mean(values); % paper meanHV, not the worst-party score
end
