function report=run_corrected(folder,caseIds,seeds)
%RUN_CORRECTED  UAV paper-compatible entry point for one local repository.
% run_corrected() uses seeds 91:120 for every method and all six cases.
% run_corrected([],1:6,1:30) replays the previous default block.
% run_corrected('trial',1,91) runs all algorithms on one seed of case 1.
% A preview intentionally does not emit a full 30-run inference table.
% Use one repository per MATLAB session.
    repo='MPUAV';
    root=fileparts(mfilename('fullpath'));
    initialPath=path; initialStream=rng;
    cleanupPath=onCleanup(@()path(initialPath)); %#ok<NASGU>
    cleanupRandom=onCleanup(@()rng(initialStream)); %#ok<NASGU>
    if nargin<1 || isempty(folder), folder=tempname(root); end
    if isstring(folder), folder=char(folder); end
    if isfolder(folder) || isfile(folder)
        error('chen:Exists','Use a new output directory so that earlier trials cannot be overwritten.');
    end
    if strcmp(repo,'MPUAV')
        names={'OptAll','OptMPNDS','OptMPNDS2','MPNNIA','MPHEIA','MPAIMA'};
        labels={'NSGA-II','OptMPNDS','OptMPNDS2','BPNNIA','BPHEIA','BPAIMA'};
        count=6; budget=80000; div=2;
    else
        names={'OptAll','NSGAIII','OptMPNDS','OptMPNDS2','MPHEIA','MPNNIA','MPAIMA','MPIA2'};
        labels={'NSGA-II','NSGA-III','MPNDS','MPNDS2','BPHEIA','BPNNIA','BPAIMA','MPIA'};
        count=12; budget=140000; div=1;
    end
    if nargin<2 || isempty(caseIds), caseIds=1:count; end
    defaultSeeds = 91:120;
    seedBlocks = [1:30; 31:60; 61:90; defaultSeeds];
    if nargin<3 || isempty(seeds), seeds=defaultSeeds; end
    assert(isvector(caseIds) && all(ismember(caseIds,1:count)) && numel(unique(caseIds))==numel(caseIds));
    assert(isvector(seeds) && all(ismember(seeds,seedBlocks(:))) && numel(unique(seeds))==numel(seeds));
    seeds=reshape(seeds,1,[]); caseIds=reshape(caseIds,1,[]);
    problemDir=fullfile(root,'Problems','MPMOP');
    addpath(root,fullfile(root,'Public'),fullfile(root,'Metrics'),problemDir,'-begin');
    assert(strcmpi(which('GLOBAL'),fullfile(root,'Public','GLOBAL.m')),'A different GLOBAL class is active. Start a fresh session.');
    assert(strcmpi(which('HV'),fullfile(root,'Metrics','HV.m')));
    fullStudy=numel(seeds)==size(seedBlocks,2) && ismember(sort(seeds),seedBlocks,'rows') ...
        && isequal(sort(caseIds),1:count);
    if fullStudy && ~exist('ranksum','file')
        error('chen:Statistics','The full report requires ranksum from Statistics and Machine Learning Toolbox.');
    end
    [ok,msg]=mkdir(folder); assert(ok,msg);
    m=numel(names); nt=numel(seeds); nc=numel(caseIds);
    scores=nan(nc,nt,m,3); refs=nan(nc,nt,4); actual=nan(nc,nt,m);
    for it=1:nc
        c=caseIds(it); prob=sprintf('MPUAV%d',1+mod(c-1,6));
        if strcmp(repo,'MPUAV')
            data=chen_map12(); mapSeed=12;
        else
            mapSeed=1213;
            if c>6, mapSeed=121314; end
            src=load(fullfile(problemDir,sprintf('map%d.mat',mapSeed)),'data');
            data=src.data;
            data.lb=double(data.lb); data.lb(1:data.Bound-1)=-1;
            data.alpha_trace=1; data.beta_trace=0.75;
        end
        assert(data.v==20 && data.dim==2*data.Bound && data.lb(1)==-1);
        for ti=1:nt
            seed=seeds(ti);
            F=cell(1,m);
            for ai=1:m
                algorithm=names{ai}; dirName=algorithm;
                if strcmp(algorithm,'MPIA2'), dirName='MPIA'; end
                if strcmp(algorithm,'MPHEIA'), dirName='MPNNIA'; end
                algdir=fullfile(root,'Algorithms',dirName);
                back=path;
                addpath(algdir,'-begin');
                assert(strcmpi(which(algorithm),fullfile(algdir,[algorithm '.m'])));
                if isfile(fullfile(algdir,'Cloning.m'))
                    assert(strcmpi(which('Cloning'),fullfile(algdir,'Cloning.m')));
                end
                N=105; if strcmp(algorithm,'NSGAIII'), N=84; end
                rng(seed,'twister');
                g=GLOBAL('-algorithm',str2func(algorithm),'-problem',str2func(prob), ...
                    '-N',N,'-save',1,'-run',1,'-evaluation',budget,'-D',data.dim,'-data',data);
                g.Start();
                calls=g.evaluated;
                assert(calls>=budget && calls<budget+500,'Unexpected evaluation count');
                actual(it,ti,ai)=calls;
                P=g.result{end,2}; chosen=MPSELECT(P,numel(P),2);
                allobjs=cat(1,P.obj); alldecs=cat(1,P.dec);
                objs=cat(1,chosen.obj); decs=cat(1,chosen.dec);
                assert(~isempty(objs) && size(objs,2)==4 && all(isfinite(allobjs(:))) && all(isfinite(alldecs(:))));
                assert(size(alldecs,2)==data.dim && all(allobjs(:)>=0));
                F{ai}=objs;
                save(fullfile(folder,sprintf('c%02d_%s_%02d.mat',c,algorithm,seed)),...
                    'c','prob','mapSeed','algorithm','seed','budget','calls','objs','decs','allobjs','alldecs','-v7');
                path(back);
            end
            joined=vertcat(F{:}); allowed=joined(:,3)<=1e5;
            assert(any(allowed),'No feasible reference. Stop without reporting empty cells.');
            r=max(joined(allowed,:),[],1); assert(all(r>0)); refs(it,ti,:)=r;
            for ai=1:m
                e=HV(F{ai}(:,1:2),r(1:2)); v=HV(F{ai}(:,3:4),r(3:4));
                scores(it,ti,ai,:)=[e v (e+v)/div];
            end
            fprintf('%s case %d seed %d complete\n',repo,c,seed);
        end
    end
    assert(all(isfinite(scores(:))) && all(isfinite(refs(:))) && all(isfinite(actual(:))));
    report=struct('project',repo,'output',folder,'isFullStudy',fullStudy,'caseIds',caseIds,'seeds',seeds,...
        'budget',budget,'references',refs,'actual',actual,'scores',scores,'deProbability',chen_de_probability());
    report.algorithms=names; report.labels=labels;
    report.metricNames={'efficiency','safety','total'};
    if fullStudy
        report.means=reshape(mean(scores,2),nc,m,3);
        report.std=reshape(std(scores,0,2),nc,m,3);
        report.var=reshape(var(scores,0,2),nc,m,3);
        report.rankSumP=nan(nc,m-1,3);
        for it=1:nc
            for j=1:3
                for ai=1:m-1
                    report.rankSumP(it,ai,j)=ranksum(scores(it,:,ai,j),scores(it,:,m,j),'method','approximate');
                end
            end
        end
        assert(all(isfinite(report.rankSumP(:))));
        tab=array2table(report.means(:,:,3),'VariableNames',names);
        tab=addvars(tab,caseIds','Before',1,'NewVariableNames','CaseID');
        writetable(tab,fullfile(folder,'means.csv'));
        save(fullfile(folder,'summary.mat'),'report','-v7');
    else
        save(fullfile(folder,'preview.mat'),'report','-v7');
        fprintf('Preview only. No full-study summary was written.\n');
    end
end
