function results = Run_CAR_T_Dual_Inputs()
% Search for an inner-compartment Anderson circuit. Only Block 0 can use
% reverse cytosolic enzyme reactions with a negative Puniya lower bound.
% Other enzyme roles use +1 relative to the model's stoichiometry.
% Membrane carriers keep either direction when Puniya bounds allow it.
% Run with Puniya2021_TNM1055.xml and COBRA on the MATLAB path.
% Reuses validated Anderson modules and membrane interfaces from an earlier
% results folder beside this file or in the working directory. Both S/F
% branches are searched afresh with AMP excluded as a reactant or product.
% Results are written separately to CAR_T_Dual_Inputs.
% Block 0S starts at cytosolic cAMP. Block 0F starts at cytosolic DAG and
% supplies an independent input carrier into F. The two signals are given
% boundary inputs from the proposed vesicle transducer.
% The computational compartment uses the previous native c/m enzyme
% projection. Cytosolic reactions have a separate metabolite pool.
% CoA is the searched Anderson intermediate. The existing BBOX1 template
% remains available for a cytosolic carnitine S branch.
%
% Search stages
% 1. Find a forward core and independent one- and two-copy losses.
% 2. Find direct inner-membrane interfaces for S and F with independent
%    forward terminal producer and sink candidates.
%    S is a cytosolic cargo feeding the production core. F is an internal
%    counter-substrate controlling import of a linear-loss co-substrate.
% 3. Build AMP-free S/F arms with 3 reactions for each arm,
%    counting each sink. Search each messenger connector and join them
%    only if the resulting arms are mutually isolated.
% 4. Reserve forward neuron entries and test
%    independent counter drains. If none supports a neuron for a given
%    counter formation/output, let the neuron's first reaction drain C.
% 5. Join the forward GSH output.
% A failed stage remains visible in the TXT and coverage CSVs.

cfg=struct('maxParticipants',16,'maxCoreDepth',6,'maxCoreStates',30000, ...
    'maxCoreClosures',95000,'maxModules',800,'maxMembraneTests',200000, ...
    'maxConfigurations',8,'slowBranchReactions',3,'fastBranchReactions',3, ...
    'maxBranchTestsPerDepth',200000,'maxBranchStatesPerDepth',20000, ...
    'maxBranchRailsPerDepth',6000,'maxBranchPairTests',200000,'maxBranchPairs',600, ...
    'maxDesignTests',120000,'maxDesigns',1000, ...
    'maxCounterLeakTests',20000,'maxCounters',70, ...
    'neuronMinDepth',2,'neuronMaxDepth',6,'maxNeuronPathStates',1000, ...
    'maxNeuronsPerCounter',12,'maxSteps',6,'maxFastConnectorSteps',8, ...
    'maxStates',8000,'maxExpansions',16000, ...
    'maxRoutesPerEndpoint',16,'maxInterfaceJoinTests',200000);
outputDir=fullfile(pwd,'CAR_T_Dual_Inputs');
if ~isfolder(outputDir),mkdir(outputDir);end
root=addCodeParent();
modelName='Puniya2021_TNM1055.xml';
modelPath=fullfile(fileparts(mfilename('fullpath')),modelName);
if ~isfile(modelPath),modelPath=findNamed(root,modelName);end
assert(~isempty(modelPath),'Anderson:Model','Could not find %s in the usual locations.',modelName);
assert(exist('readCbModel','file')~=0,'Anderson:COBRA','COBRA readCbModel must be on the MATLAB path.');
model=normalizeModel(readCbModel(modelPath));
[base,comp,~,meta]=readModelLayout(model,modelPath);
[R,P,known,~,sbmlEC]=readGrossStoichiometry(model,modelPath,meta);
[ctx,mem,inputCtx]=prepareForwardModel(model,base,comp,R,P,known,sbmlEC,cfg);
I=poolIndex(ctx.ids,"coa[in]");
scriptDir=fileparts(mfilename('fullpath'));
saved=[];
for previous=["CAR_T_DAG_Short_Branches","CAR_T_DAG_Extended_Branches","CAR_T_DAG_Block0", ...
        "CAR_T_AMP_Free_Branches","CAR_T_Reverse_Block0", ...
        "CAR_T_Forward_Counter_Neuron","CAR_T_Forward_Enzymes"]
    for location=reshape(unique([string(pwd),string(scriptDir)],'stable'),1,[])
        saved=loadSavedInterfaces(fullfile(location,previous),ctx,mem,I);
        if ~isempty(saved),break;end
    end
    if ~isempty(saved),break;end
end
if isempty(saved)
    [modules,mt,searchAudit]=findForwardModules(I,ctx,mem,cfg);
    [interfaces,it,screenLimit]=findDirectInterfaces(modules,mem,I,ctx,cfg);
    interfaceIDs=(1:numel(interfaces))';
else
    modules=saved.modules;mt=saved.moduleTable;searchAudit=saved.coreCoverage;
    interfaces=saved.interfaces;it=saved.interfaceTable;
    screenLimit=saved.screenLimit;interfaceIDs=saved.interfaceIDs;
    fprintf('Reusing validated Anderson modules for %d saved interfaces. Searching new AMP-free branches.\n',numel(interfaces));
end
writetable(mt,fullfile(outputDir,'01_Forward_Anderson_Modules.csv'));
writetable(searchAudit,fullfile(outputDir,'01_Forward_Core_Coverage.csv'));
fprintf('Forward-only enzyme search | %d CoA modules in catalog.\n',height(mt));
writetable(it,fullfile(outputDir,'02_Direct_Membrane_Interfaces.csv'));
fprintf('Membrane screen | %d interface combinations retained.\n',numel(interfaces));

G=buildInterfaceGraph(ctx);
outside=endsWith(inputCtx.names(inputCtx.rx),"__cyt")|inputCtx.names(inputCtx.rx)=="BBOX1_CURATED";
G0=buildInterfaceGraph(inputCtx,outside);
fprintf('Block 0 | %d cytosolic reverse orientations available.\n',nnz(inputCtx.direction==-1));
local=cell(numel(interfaces),1);
summaryRows=cell(numel(interfaces),17);
for k=1:numel(interfaces)
    dirName=sprintf('Interface_%02d',interfaceIDs(k));
    folder=fullfile(outputDir,dirName);if ~isfolder(folder),mkdir(folder);end
    fprintf('Interface %d/%d | S=%s F=%s.\n',k,numel(interfaces), ...
        ctx.ids(mem(interfaces(k).s).outer),ctx.ids(interfaces(k).F));
    if isempty(saved)
        m=modules(interfaces(k).module);
    else
        m=modules(k);
    end
    local{k}=runForwardInterface(folder,ctx,G,inputCtx,G0,m,interfaces(k),mem,I,cfg);
    a=local{k};
    summaryRows(k,:)={interfaceIDs(k),interfaces(k).module,a.branchPairs,a.counterCount,a.neuronCount, ...
        a.completeCount,a.stageLimit,string(dirName),a.independentNeurons,a.sharedNeurons,a.neuronLimit, ...
        a.campRoutes,a.dagRoutes,a.sRails,a.fRails,a.campArms,a.dagArms};
end
summary=cellTable(summaryRows,{'InterfaceID','ModuleID','MatchedBranchPairs','ForwardCounters', ...
    'ForwardNeurons','CompleteDesigns','StageLimitReached','ReportFolder', ...
    'IndependentDrainNeurons','NeuronEntryDrainNeurons','NeuronStageLimitReached', ...
    'CAMPRoutes','DAGRoutes','AMPFreeSRails','AMPFreeFRails','SArmsWithCAMP','FArmsWithDAG'}, ...
    {'double','double','double','double','double','double','logical','string','double','double','logical', ...
    'double','double','double','double','double','double'});
writetable(summary,fullfile(outputDir,'10_Forward_Interface_Summary.csv'));
reportFile=fullfile(outputDir,'Step_2_Results.txt');
writeForwardSummary(reportFile,ctx,modules,height(mt),summary,local,outputDir,searchAudit,screenLimit,I,cfg);
fprintf('Dual-input results | %s.\n',reportFile);
results=struct('modules',mt,'coreCoverage',searchAudit,'directInterfaces',it, ...
    'interfaceSummary',summary,'membraneScreenLimitReached',screenLimit,'reportFile',reportFile);
end

function saved=loadSavedInterfaces(folder,ctx,mem,I)
saved=[];
file=fullfile(folder,'10_Forward_Interface_Summary.csv');
if ~isfile(file),return;end
try
    summary=readtable(file,'TextType','string');
    if isempty(summary),return;end
    mt=readtable(fullfile(folder,'01_Forward_Anderson_Modules.csv'),'TextType','string');
    audit=readtable(fullfile(folder,'01_Forward_Core_Coverage.csv'),'TextType','string');
    T=readtable(fullfile(folder,'02_Direct_Membrane_Interfaces.csv'),'TextType','string');
    oldReport=fileread(fullfile(folder,'Step_2_Results.txt'));
    screenLimit=contains(oldReport,'membrane screen or retention cap reached: 1.');
    modules=struct('path',{},'linear',{},'pairLoss',{},'flux',{},'net',{},'feed',{},'parts',{});
    interfaces=struct('module',{},'s',{},'f',{},'F',{});
    for k=1:height(summary)
        row=T(T.InterfaceID==summary.InterfaceID(k),:);
        assert(height(row)==1&&row.ModuleID==summary.ModuleID(k),'Anderson:SavedStages','Interface IDs do not match.');
        parent=fullfile(folder,summary.ReportFolder(k));
        S=readtable(fullfile(parent,'03_Anderson_Motif.csv'),'TextType','string');
        mod=mt(mt.ModuleID==row.ModuleID,:);
        assert(height(mod)==1&&mod.I_ID==ctx.ids(I),'Anderson:SavedStages','Saved I does not match.');
        p=savedReactionPath(mod.ProductionReactionIDs,ctx);
        l=savedReactionPath(mod.LinearLossID,ctx);q=savedReactionPath(mod.PairLossID,ctx);
        x=S.CoreFluxMultiplier(startsWith(S.Role,"r_I_production_"));
        assert(numel(x)==numel(p)&&all(isfinite(x)&x>0) ...
            &&all(ctx.known([p l q])),'Anderson:SavedStages','Saved core coefficients are invalid.');
        A=ctx.A(:,p);B=ctx.B(:,p);net=(B-A)*x;
        internal=any(A>1e-8,2)&any(B>1e-8,2)&~ctx.currency;
        internal(I)=false;
        assert(all(abs(net(internal))<1e-8)&&abs(A(I,:)*x-1)<1e-8 ...
            &&abs(B(I,:)*x-2)<1e-8&&moduleIsolated(p,l,q,I,ctx), ...
            'Anderson:SavedStages','Saved core stoichiometry changed.');
        net(abs(net)<1e-8)=0;
        feed=find(net<-1e-8&~ctx.currency);
        m=struct('path',p,'linear',l,'pairLoss',q,'flux',x,'net',net,'feed',feed, ...
            'parts',unique(vertcat(ctx.parts{[p l q]})));
        s=savedMembrane(S(S.Role=="r_T_S",:),row.CytosolicS,row.ProductionFeed,mem,ctx);
        f=savedMembrane(S(S.Role=="r_T_F",:),"",row.LinearRemovalFeed,mem,ctx);
        F=poolIndex(ctx.ids,row.InsideF);
        assert(ismember(F,mem(f).counters)&&ismember(mem(s).inner,feed), ...
            'Anderson:SavedStages','Saved gate is incompatible with the current module.');
        validate=forwardScaffold(m,mem(s),mem(f),ctx);
        assert(isequal(validate.Role,S.Role)&&isequal(validate.ReactionID,S.ReactionID) ...
            &&isequal(validate.Direction,S.Direction)&&isequal(validate.Equation,S.Equation), ...
            'Anderson:SavedStages','Saved motif differs from the current oriented reactions.');
        modules(k)=m;
        interfaces(k)=struct('module',row.ModuleID,'s',s,'f',f,'F',F);
    end
    audit.LimitReached=savedLogical(audit.LimitReached);
    saved=struct('modules',modules,'moduleTable',mt,'coreCoverage',audit,'interfaces',interfaces, ...
        'interfaceTable',T,'interfaceIDs',summary.InterfaceID,'screenLimit',screenLimit);
catch problem
    warning('Anderson:SavedStages','Could not reuse saved stages (%s). Running from the model.',problem.message);
end
end

function path=savedReactionPath(ids,ctx)
[ok,path]=ismember(split(string(ids),';'),ctx.names(ctx.rx));
assert(all(ok),'Anderson:SavedStages','A saved reaction is missing or is not forward.');
path=path(:)';
end

function k=savedMembrane(row,outer,inner,mem,ctx)
assert(height(row)==1,'Anderson:SavedStages','A saved membrane role is missing.');
rx=[mem.rx]; ids=ctx.model.nativeID(rx);
matches=ids(:)'==row.ReactionID&[mem.direction]==row.Direction ...
    &[mem.inner]==poolIndex(ctx.ids,inner);
if outer~="",matches=matches&[mem.outer]==poolIndex(ctx.ids,outer);end
k=find(matches);
assert(isscalar(k),'Anderson:SavedStages','A saved membrane direction or cargo is ambiguous or unavailable.');
end

function values=savedLogical(values)
values=ismember(lower(string(values)),["1","true"]);
end

function [modules,T,audit]=findForwardModules(I,ctx,mem,cfg)
% Screen the losses first. For each pair-loss, retain only closures that
% leave at least one independent single-copy removal available.
a=full(ctx.A(I,:));b=full(ctx.B(I,:));
inside=endsWith(ctx.ids,"[in]");
enzyme=ctx.known(:)'&~cellfun(@isempty,ctx.parts(:))';
for q=reshape(find(enzyme),1,[])
    enzyme(q)=all(inside(ctx.parts{q}));
end
scale=nan(size(a));
for o=reshape(find(enzyme&a>1e-8),1,[])
    [s,ok]=primitiveReactionScale(ctx.A(:,o),ctx.B(:,o));
    if ok,scale(o)=s;end
end
linear=find(abs(a.*scale-1)<1e-8&b<1e-8);
quadratic=find(abs(a.*scale-2)<1e-8&(b<1e-8|abs(b.*scale-1)<1e-8));
fCarriers=arrayfun(@(t)~isempty(t.counters),mem);
fFeeds=unique([mem(fCarriers).inner]);
fFeeds(fFeeds==I)=[];
directF=any(ctx.A(fFeeds,linear)-ctx.B(fFeeds,linear)>1e-8,1);
linear=[linear(directF) linear(~directF)];
modules=struct('path',{},'linear',{},'pairLoss',{},'flux',{},'net',{},'feed',{},'parts',{});
seen=containers.Map('KeyType','char','ValueType','logical');
auditRows=cell(0,8);
% Retest the previously verified forward-only example on the loaded model.
keys=ctx.names(ctx.rx);
[ok,example]=ismember(["HMR_2610","FAS160COA","C160CPT1","DCHOLESTANCOAc","3HPVSTETCOAhcm"],keys);
if all(ok)&&all(enzyme(example))&&ismember(example(4),linear)&&ismember(example(5),quadratic)
    path=example(1:3);l=example(4);q=example(5);
    [x,~,~]=checkForwardCore(I,path,ctx);
    if ~isempty(x)&&moduleIsolated(path,l,q,I,ctx)
        modules=appendForwardModule(modules,path,l,q,x,ctx,seen,cfg);
    end
end
cons=cell(numel(ctx.ids),1);prod=cons;
for o=reshape(find(enzyme),1,[])
    for k=reshape(find(ctx.A(:,o)>1e-8&~ctx.currency),1,[]),cons{k}(end+1)=o;end
    for k=reshape(find(ctx.B(:,o)>1e-8&~ctx.currency),1,[]),prod{k}(end+1)=o;end
end
for q=reshape(quadratic,1,[])
    qParts=setdiff(ctx.parts{q},I);
    allowed=linear(linear~=q);
    allowed=allowed(arrayfun(@(o)isempty(intersect(ctx.parts{o},qParts)),allowed));
    if isempty(allowed),continue;end
    before=numel(modules);
    keep=enzyme&~full(any(ctx.A(qParts,:)+ctx.B(qParts,:)>1e-8,1));
    keep(q)=false;
    % If a path uses an enzyme, it must leave the same removal candidate
    % independent after every step. Carry that candidate set through DFS.
    compat=cell(numel(ctx.rx),1);
    for o=reshape(find(keep),1,[])
        conflict=setdiff(ctx.parts{o},I);
        compat{o}=allowed(allowed~=o);
        compat{o}=compat{o}(arrayfun(@(l)isempty(intersect(ctx.parts{l},conflict)),compat{o}));
        keep(o)=~isempty(compat{o});
    end
    distance=forwardReturnDistance(I,keep,prod,ctx);
    supports=containers.Map('KeyType','char','ValueType','logical');
    states=0;closures=0;unresolved=0;capped=false;depthDone=0;
    fprintf('Core search | pair-loss %s | %d compatible forward linear-loss options.\n', ...
        rxText(q,ctx),numel(allowed));
    for d=1:cfg.maxCoreDepth
        stack=struct('node',I,'path',[],'trace',I,'loss',allowed);
        while ~isempty(stack)
            if states>=cfg.maxCoreStates||closures>=cfg.maxCoreClosures||numel(modules)>=cfg.maxModules
                capped=true;break;
            end
            st=stack(end);stack(end)=[];states=states+1;
            for o=reshape(cons{st.node},1,[])
                if closures>=cfg.maxCoreClosures||numel(modules)>=cfg.maxModules,capped=true;break;end
                if ~keep(o)||ismember(o,st.path),continue;end
                ls=intersect(st.loss,compat{o},'stable');
                if isempty(ls),continue;end
                path=[st.path o];
                if numel(path)==d&&ctx.B(I,o)>1e-8
                    key=sprintf('%d,',sort(path));
                    if isKey(supports,key),continue;end
                    supports(key)=true;closures=closures+1;
                    [x,~,failed]=checkForwardCore(I,path,ctx);
                    unresolved=unresolved+failed;
                    if isempty(x),continue;end
                    for l=reshape(ls,1,[])
                        modules=appendForwardModule(modules,path,l,q,x,ctx,seen,cfg);
                        if numel(modules)>=cfg.maxModules,break;end
                    end
                elseif numel(path)<d
                    next=find(ctx.B(:,o)>1e-8&~ctx.currency&distance<=d-numel(path));
                    for m=reshape(setdiff(next,st.trace),1,[])
                        stack(end+1)=struct('node',m,'path',path,'trace',[st.trace m],'loss',ls); %#ok<AGROW>
                    end
                end
            end
            if capped,break;end
        end
        if capped,break;end
        depthDone=d;
    end
    auditRows(end+1,:)={rxText(q,ctx),numel(allowed),states,closures,unresolved, ...
        depthDone,numel(modules)-before,capped}; %#ok<AGROW>
end
rows=cell(numel(modules),9);
for k=1:numel(modules)
    m=modules(k);p=m.path;
    rows(k,:)={k,ctx.ids(I),rxText(p,ctx),numel(p),joinText(compose('%.9g',m.flux),';'), ...
        joinText(ctx.ids(m.feed),';'),rxText(m.linear,ctx),rxText(m.pairLoss,ctx), ...
        equation(max(-m.net,0),max(m.net,0),ctx.model)};
end
T=cellTable(rows,{'ModuleID','I_ID','ProductionReactionIDs','ProductionSteps','FluxMultipliers', ...
    'NetConsumedFeeds','LinearLossID','PairLossID','CoreNetEquation'}, ...
    {'double','string','string','double','string','string','string','string','string'});
audit=cellTable(auditRows,{'PairLossID','IndependentLinearLosses','PathStates','ClosureTests', ...
    'SolverUnresolved','CompletedDepth','NewModules','LimitReached'}, ...
    {'string','double','double','double','double','double','double','logical'});
end

function distance=forwardReturnDistance(I,allowed,prod,ctx)
distance=inf(numel(ctx.ids),1);distance(I)=0;queue=I;head=1;
while head<=numel(queue)
    m=queue(head);head=head+1;
    for o=reshape(prod{m},1,[])
        if ~allowed(o),continue;end
        next=find(ctx.A(:,o)>1e-8&~ctx.currency&isinf(distance));
        distance(next)=distance(m)+1;
        queue=[queue reshape(next,1,[])]; %#ok<AGROW>
    end
end
end

function [flux,net,unresolved]=checkForwardCore(I,path,ctx)
a=ctx.A(:,path);b=ctx.B(:,path);N=b-a;
internal=find(any(a>1e-8,2)&any(b>1e-8,2)&~ctx.currency);
internal(internal==I)=[];
M=full([N(internal,:);a(I,:);b(I,:)]);
[flux,solved]=positiveFlux(M,[zeros(numel(internal),1);1;2]);
net=[];unresolved=~solved;
if isempty(flux),return;end
net=N*flux;
feed=find(net<-1e-8);
supplied=ctx.currency;supplied(feed)=true;
unseeded=substrateClosure(supplied,a,b);
supplied(I)=true;
[~,fired]=substrateClosure(supplied,a,b);
if isempty(feed)||unseeded(I)||~all(fired),flux=[];end
end

function ok=moduleIsolated(path,l,q,I,ctx)
p=unique(vertcat(ctx.parts{path}));
ok=~any(ismember([l q],path))&&l~=q ...
    &&isempty(setdiff(intersect(p,ctx.parts{l}),I)) ...
    &&isempty(setdiff(intersect(p,ctx.parts{q}),I)) ...
    &&isempty(setdiff(intersect(ctx.parts{l},ctx.parts{q}),I));
end

function modules=appendForwardModule(modules,path,l,q,x,ctx,seen,cfg)
if numel(modules)>=cfg.maxModules,return;end
key=sprintf('%d,',[l q sort(path)]);
if isKey(seen,key),return;end
seen(key)=true;
net=(ctx.B(:,path)-ctx.A(:,path))*x;
net(abs(net)<1e-8)=0;
modules(end+1)=struct('path',path,'linear',l,'pairLoss',q,'flux',x,'net',net, ...
    'feed',find(net<-1e-8&~ctx.currency),'parts',unique(vertcat(ctx.parts{[path l q]}))); %#ok<AGROW>
end

function [spec,T,capped]=findDirectInterfaces(modules,mem,I,ctx,cfg)
spec=struct('module',{},'s',{},'f',{},'F',{});
rows=cell(0,9);tests=0;capped=false;
byInner=cell(numel(ctx.ids),1);
for j=1:numel(mem),byInner{mem(j).inner}(end+1)=j;end
for k=1:numel(modules)
    m=modules(k);
    l=m.linear;
    fFeeds=find(ctx.A(:,l)-ctx.B(:,l)>1e-8&~ctx.currency);
    fFeeds(fFeeds==I)=[];
    sPorts=[byInner{m.feed}];fPorts=[byInner{fFeeds}];
    for s=reshape(unique(sPorts,'stable'),1,[])
        st=mem(s);
        if ~isempty(setdiff(intersect(st.parts,m.parts),st.inner)),continue;end
        for f=reshape(unique(fPorts,'stable'),1,[])
            if tests>=cfg.maxMembraneTests||numel(spec)>=cfg.maxConfigurations
                capped=true;break;
            end
            tests=tests+1;ft=mem(f);
            if st.rx==ft.rx||~isempty(intersect(st.parts,ft.parts)) ...
                    ||~isempty(setdiff(intersect(ft.parts,m.parts),ft.inner)),continue;end
            forbidden=union(m.parts,union(st.parts,ft.parts));
            modulesRx=ctx.rx([m.path m.linear m.pairLoss]);
            used=[modulesRx(:);st.rx;ft.rx];
            if ~hasForwardBranchTerminals(st.outer,forbidden,used,ctx),continue;end
            for F=reshape(ft.counters,1,[])
                if F==I||~hasForwardBranchTerminals(F,forbidden,used,ctx),continue;end
                if numel(spec)>=cfg.maxConfigurations,capped=true;break;end
                spec(end+1)=struct('module',k,'s',s,'f',f,'F',F); %#ok<AGROW>
                rows(end+1,:)={numel(spec),k,ctx.ids(st.outer),ctx.ids(st.inner), ...
                    ctx.model.nativeID(st.rx),ctx.ids(F),ctx.ids(ft.inner),ctx.model.nativeID(ft.rx), ...
                    st.direction==1&&ft.direction==1}; %#ok<AGROW>
            end
            if capped,break;end
        end
        if capped,break;end
    end
    if capped,break;end
end
T=cellTable(rows,{'InterfaceID','ModuleID','CytosolicS','ProductionFeed','STransportID', ...
    'InsideF','LinearRemovalFeed','FTransportID','BothTransfersForward'}, ...
    {'double','double','string','string','string','string','string','string','logical'});
end

function ok=hasForwardBranchTerminals(target,parts,used,ctx)
ok=false;
producers=ctx.to{target};sinks=ctx.from{target};
producers=producers(ctx.hasEC(producers)&ctx.branchAllows(producers));
sinks=sinks(ctx.hasEC(sinks)&ctx.branchAllows(sinks));
for a=reshape(producers,1,[])
    if ~isolated(a,used,parts,target,ctx),continue;end
    for b=reshape(sinks,1,[])
        if isolated(b,used,parts,target,ctx) ...
                &&isolated(b,ctx.rx(a),ctx.parts{a},target,ctx) ...
                &&controlsOK(ctx.rx([a b]),ctx)
            ok=true;return;
        end
    end
end
end

function mem=forwardMembranes(A,B,ids,lb,ub,known,idx,currency)
mem=struct('outer',{},'inner',{},'rx',{},'direction',{},'parts',{},'counters',{});
cyt=endsWith(ids,"[cyt]");inner=endsWith(ids,"[in]");
[hasIn,other]=ismember(replace(ids,"[cyt]","[in]"),ids);
[hasOut,cytCopy]=ismember(replace(ids,"[in]","[cyt]"),ids);
for o=reshape(idx,1,[])
    if ~known(o),continue;end
    for d=[1 -1]
        if (d==1&&ub(o)<=0)||(d==-1&&lb(o)>=0),continue;end
        n=(B(:,o)-A(:,o))*d;parts=find(A(:,o)+B(:,o)>1e-8&~currency);
        back=find(inner&hasOut&~currency&n<-1e-8);
        back=back(abs(n(back)+n(cytCopy(back)))<1e-8);
        for u=reshape(find(cyt&hasIn&~currency&n<-1e-8),1,[])
            v=other(u);
            if ~inner(v)||abs(n(u)+n(v))>1e-8,continue;end
            mem(end+1)=struct('outer',u,'inner',v,'rx',o,'direction',d, ...
                'parts',parts,'counters',back); %#ok<AGROW>
        end
    end
end
end

function a=runForwardInterface(folder,ctx,G,inputCtx,G0,m,spec,mem,I,cfg)
st=mem(spec.s);ft=mem(spec.f);
motif=forwardMotif(m,st,ft,spec.F,I,ctx);
scaffold=forwardScaffold(m,st,ft,ctx);
[slow,ss,sa,sd]=findBranchRails(motif.S,motif,ctx,cfg,"S",cfg.slowBranchReactions);
[fast,fs,fa,fd]=findBranchRails(motif.F,motif,ctx,cfg,"F",cfg.fastBranchReactions);
writetable(scaffold,fullfile(folder,'03_Anderson_Motif.csv'));
writetable(describeBranchRails(slow,fast,ctx),fullfile(folder,'04_Branch_Rails.csv'));
writetable([sa;fa],fullfile(folder,'04_Branch_Terminal_Audit.csv'));
writetable([sd;fd],fullfile(folder,'04_Branch_Depth_Coverage.csv'));

camp=poolIndex(ctx.ids,"camp[cyt]");dag=poolIndex(ctx.ids,"dag_hs[cyt]");
fprintf('Independent inputs | %d S arms, %d F arms. Searching cAMP to S.\n',numel(slow),numel(fast));
[campRoutes,SL,SA]=searchArmConnectors(camp,dag,slow,mem,motif,G0,inputCtx,cfg,false);
writetable(describeRoutes(campRoutes,inputCtx,"cAMP_to_S"),fullfile(folder,'08_CAMP_to_S_Routes.csv'));
writetable(SL,fullfile(folder,'08_CAMP_to_S_Links.csv'));
writetable(SA,fullfile(folder,'08_CAMP_to_S_Coverage.csv'));
fprintf('Independent inputs | %d cAMP-to-S links. Searching DAG to F.\n',height(SL));
amp=poolIndex(ctx.ids,["amp[cyt]","amp[in]"]);
fastCfg=cfg;fastCfg.maxSteps=cfg.maxFastConnectorSteps;
[dagRoutes,FL,FA]=searchArmConnectors(dag,[camp amp],fast,mem,motif,G0,inputCtx,fastCfg,true);
writetable(describeRoutes(dagRoutes,inputCtx,"DAG_to_F_carrier"),fullfile(folder,'08_DAG_to_F_Routes.csv'));
writetable(FL,fullfile(folder,'08_DAG_to_F_Links.csv'));
writetable(FA,fullfile(folder,'08_DAG_to_F_Coverage.csv'));
[branches,BT,bs]=joinTriggeredArms(slow,fast,mem,SL,FL,campRoutes,dagRoutes,inputCtx,ctx,cfg);
writetable(BT,fullfile(folder,'04_Matched_Branches.csv'));
fprintf('Independent inputs | %d DAG-to-F links | %d isolated dual-input branch pairs.\n',height(FL),height(BT));

[counters,C,neurons,N,ca,nv,entryAudit,cs]=findCounterNeuronPairs(motif,ctx,cfg);
[designs,ds]=joinDesigns(branches,neurons,counters,ctx,cfg);
gsh=poolIndex(ctx.ids,"gthrd[in]");gssg=poolIndex(ctx.ids,"gthox[in]");
[g,outc]=searchGlutathioneOutputs(gsh,gssg,N,ctx,motif,G,cfg);
links=linkNeuronOutputs(g,neurons,counters,C,N,ctx);
[complete,joinCapped]=joinInterfaces(designs,branches,N,g,links,ctx,cfg);
writetable(C,fullfile(folder,'05_Counter_Candidates.csv'));
writetable(ca,fullfile(folder,'05_Counter_Formation_Audit.csv'));
writetable(N,fullfile(folder,'06_Neuron_Candidates.csv'));
writetable(nv,fullfile(folder,'06_Neuron_Search_Coverage.csv'));
writetable(entryAudit,fullfile(folder,'06_Neuron_Entry_Audit.csv'));
writetable(designs,fullfile(folder,'07_Branch_Counter_Neuron_Designs.csv'));
writetable(struct2table([ss;fs;bs;cs;ds]),fullfile(folder,'07_Design_Coverage.csv'));
writetable(describeRoutes(g,ctx,"m_Nd_to_GSH_via_GTHS"),fullfile(folder,'09_Glutathione_Routes.csv'));
writetable(outc,fullfile(folder,'09_Glutathione_Coverage.csv'));
writetable(links,fullfile(folder,'09_Glutathione_Neuron_Links.csv'));
writetable(complete,fullfile(folder,'10_Complete_Designs.csv'));
file=fullfile(folder,'Step_2_Results.txt');
writeInnerReport(file,inputCtx,motif,scaffold,slow,fast,mem,branches,designs,counters,neurons,C,N, ...
    campRoutes,dagRoutes,SL,FL,g,links,complete,joinCapped,cfg);
neuronLimit=any(nv.StateLimitReached|nv.CandidateLimitReached);
a=struct('branchPairs',height(BT),'counterCount',height(C),'neuronCount',height(N), ...
    'sRails',numel(slow),'fRails',numel(fast),'campRoutes',numel(campRoutes),'dagRoutes',numel(dagRoutes), ...
    'campArms',numel(unique(SL.RailID)),'dagArms',numel(unique(FL.RailID)), ...
    'independentNeurons',sum(N.DrainMode=="IndependentDrain"), ...
    'sharedNeurons',sum(N.DrainMode=="NeuronEntryDrain"),'neuronLimit',neuronLimit, ...
    'completeCount',height(complete),'stageLimit',any([ss.LimitReached,fs.LimitReached,bs.LimitReached, ...
    cs.LimitReached,ds.LimitReached,joinCapped,neuronLimit]) ...
    ||any(SA.SearchCapReached)||any(FA.SearchCapReached)||any(outc.SearchCapReached),'reportFile',file);
end

function motif=forwardMotif(m,st,ft,F,I,ctx)
coreRx=ctx.rx(m.path(:));
motif=struct('I',I,'S',st.outer,'F',F,'SFeed',st.inner,'FFeed',ft.inner, ...
    'rx',[st.rx;ft.rx;coreRx;ctx.rx(m.linear);ctx.rx(m.pairLoss)], ...
    'parts',union(m.parts,union(st.parts,ft.parts)));
end

function T=forwardScaffold(m,st,ft,ctx)
n=numel(m.path);
rr=ctx.rx([m.path m.linear m.pairLoss]);rx=[st.rx;ft.rx;rr(:)];
ds=[st.direction;ft.direction;ones(n+2,1)];
role=["r_T_S";"r_T_F";reshape(numberedLabels("r_I_production_",n),[],1); ...
    "r_I_linear_removal";"r_I_quadratic_removal"];
weights=[NaN;NaN;m.flux(:);NaN;NaN];
eq=strings(numel(rx),1);
for k=1:numel(rx)
    a=ctx.reportContext.R(:,rx(k));b=ctx.reportContext.P(:,rx(k));
    if ds(k)<0,[a,b]=deal(b,a);end
    eq(k)=equation(a,b,ctx.model);
end
T=table(role,rx,ctx.model.nativeID(rx),ds,eq,weights, ...
    'VariableNames',{'Role','Index','ReactionID','Direction','Equation','CoreFluxMultiplier'});
end

function writeForwardSummary(file,ctx,modules,moduleCount,T,local,root,audit,screenLimit,I,cfg)
[fid,message]=fopen(file,'wt','n','UTF-8');
assert(fid>=0,'Anderson:Report','Could not write %s: %s',file,message);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
report(fid,'BLOCK 0 -> FAST/SLOW BRANCHES -> ANDERSON CANCELLER -> CONSUMING COUNTER -> ONE CONSUMING NEURON -> GLUTATHIONE');
report(fid,'Direction policy: Block 0 can use model-permitted reverse cytosolic enzymes. All other enzymes use +1 relative to model.S. Transport follows model bounds.');
report(fid,'Input policy: cytosolic cAMP supplies S. Cytosolic DAG supplies F through a separate membrane input.');
report(fid,sprintf('Forward CoA modules: %d; membrane configurations tested downstream: %d; complete designs: %d.', ...
    moduleCount,height(T),sum(T.CompleteDesigns)));
report(fid,sprintf('Core coverage cap reached: %d; membrane screen or retention cap reached: %d.', ...
    any(audit.LimitReached),screenLimit));
if ~isempty(local)
    [~,ix]=sortrows([-T.CompleteDesigns -T.MatchedBranchPairs -T.FArmsWithDAG ...
        -T.SArmsWithCAMP -T.ForwardNeurons T.InterfaceID]);
    report(fid,sprintf('Best retained interface: %d. Full per-interface reports are in %s.',T.InterfaceID(ix(1)),root));
    report(fid,fileread(local{ix(1)}.reportFile));
elseif ~isempty(modules)
    m=modules(1);r=ctx.reportContext;r.signalIndices=I;r.signalLabels="I";
    step2Section(fid,'CANDIDATE 1 | PARTIAL PARENT, NOT A COMPLETE CIRCUIT');
    report(fid,'SIGNAL METABOLITE MAP');step2Signal(fid,'I',I,r.model);
    report(fid,'No direct S/F membrane combination with forward branch endpoints passed in the retained search.');
    report(fid,'The following core and losses passed the forward-only intracellular checks.');
    printReportPath(fid,m.path,numberedLabels("r_I_production_",numel(m.path)),ctx,r);
    printReportPath(fid,[m.linear m.pairLoss],["r_I_linear_removal","r_I_quadratic_removal"],ctx,r);
    rx=ctx.rx([m.path m.linear m.pairLoss]);
    partial=struct('I',I,'rx',rx(:),'parts',m.parts);
    [c,C,n,N,ca,nv,entryAudit,cs]=findCounterNeuronPairs(partial,ctx,cfg);
    writetable(C,fullfile(root,'05_Core_Only_Forward_Counters.csv'));
    writetable(ca,fullfile(root,'05_Core_Only_Counter_Formation_Audit.csv'));
    writetable(N,fullfile(root,'06_Core_Only_Forward_Neurons.csv'));
    writetable(nv,fullfile(root,'06_Core_Only_Neuron_Coverage.csv'));
    writetable(entryAudit,fullfile(root,'06_Core_Only_Neuron_Entry_Audit.csv'));
    printCounterSummary(fid,C,N);
    if ~isempty(N)
        nn=n(1);counter=c(nn.counter);
        tr=poolIndex(ctx.ids,split(string(N.MetabolitePath(1))," -> "));
        [ix,sl,nr]=labelConversions(tr(:)',"m_Nin_1","m_N","r_N");
        r.signalIndices=[I ix tr(1) tr(end)];r.signalLabels=["I" sl "m_c" "m_out"];
        step2Section(fid,'COUNTER AND ONE CONSUMING NEURON');
        report(fid,'SIGNAL METABOLITE MAP');
        for j=1:numel(r.signalIndices),step2Signal(fid,r.signalLabels(j),r.signalIndices(j),r.model);end
        printCounterNeuronPath(fid,counter,nn,C.CounterID(nn.counter),N(1,:),nr,ctx,r);
    end
    report(fid,sprintf('Core-only forward counter candidates: %d; neuron candidates: %d; counter cap: %d.', ...
        height(C),height(N),cs.LimitReached));
else
    report(fid,'No forward-only CoA module was retained within the configured search. See 01_Forward_Core_Coverage.csv.');
end
end

function [ctx,mem,inputCtx]=prepareForwardModel(model,base,comp,R,P,known,sbmlEC,cfg)
n=numel(model.rxns);c=comp=="c";m=comp=="m";
[iBase,ir]=unique(base(c|m),'stable');
[oBase,orr]=unique(base(c),'stable');
ids=[iBase+"[in]";oBase+"[cyt]";"gbb[cyt]"];
assert(numel(unique(ids))==numel(ids),'Anderson:Model','Duplicate projected pool IDs.');
originalNames=string(model.mets(:));
if isfield(model,'metNames')&&numel(model.metNames)==numel(originalNames)
    originalNames=string(model.metNames(:));
end
ii=find(c|m);oo=find(c);
metNames=[originalNames(ii(ir));originalNames(oo(orr));"Gamma-butyrobetaine"];
[~,rowIn]=ismember(base(c|m)+"[in]",ids);
[~,rowOut]=ismember(base(c)+"[cyt]",ids);
Mi=sparse(rowIn,ii,ones(numel(ii),1),numel(ids),numel(base));
Mo=sparse(rowOut,oo,ones(numel(oo),1),numel(ids),numel(base));
Mm=Mi*spdiags(double(m),0,numel(base),numel(base))+Mo;
booleans=false(n,3);
for j=1:n
    p=find(R(:,j)+P(:,j)>1e-8);
    if isempty(p)||~any(R(:,j))||~any(P(:,j))||numel(p)>cfg.maxParticipants,continue;end
    if all(c(p)),booleans(j,1:2)=true;end
    if all(m(p)),booleans(j,1)=true;end
    if all(c(p)|m(p))&&any(c(p))&&any(m(p)),booleans(j,3)=true;end
end
ii=find(booleans(:,1));oo=find(booleans(:,2));mm=find(booleans(:,3));
source=[ii;oo;mm];ni=numel(ii);no=numel(oo);nt=numel(mm);
names=[string(model.rxns(ii));string(model.rxns(oo))+"__cyt";string(model.rxns(mm))+"__mem";"BBOX1_CURATED"];
nativeID=[string(model.rxns(source));"BBOX1_CURATED"];
A=[Mi*R(:,ii) Mo*R(:,oo) Mm*R(:,mm) sparse(numel(ids),1)];
B=[Mi*P(:,ii) Mo*P(:,oo) Mm*P(:,mm) sparse(numel(ids),1)];
bbox=numel(names);
bboxIn=poolIndex(ids,["gbb[cyt]","akg[cyt]","o2[cyt]"]);
bboxOut=poolIndex(ids,["crn[cyt]","succ[cyt]","co2[cyt]"]);
A(bboxIn,bbox)=1;B(bboxOut,bbox)=1;
codes=cell(numel(names),1);genes=codes;
geneIDs=string(model.genes(:));
hasGeneMatrix=isfield(model,'rxnGeneMat') ...
    &&isequal(size(model.rxnGeneMat),[n numel(geneIDs)]);
for k=1:numel(source)
    j=source(k);
    codes{k}=unique([completeECTokens(sbmlEC(j));modelECTokens(model,j)],'stable');
    genes{k}=strings(0,1);
    if hasGeneMatrix,genes{k}=geneIDs(find(model.rxnGeneMat(j,:)));end
    if isempty(genes{k})&&(~isempty(model.grRules{j})||~isempty(model.rules{j}))
        [~,g]=decodeGPR(string(model.grRules{j}),string(model.rules{j}),geneIDs);
        gs=split(g,';');genes{k}=gs(gs~="");
    end
end
codes{bbox}="1.14.11.1";genes{bbox}="BBOX1";
present=[known(source);true];
low=[model.lb(source);0];high=[model.ub(source);1];
projected=struct('mets',{cellstr(ids)},'metNames',{cellstr(metNames)},'rxns',{cellstr(names)}, ...
    'nativeID',nativeID,'rxnNames',{[model.rxnNames(source);{'Gamma-butyrobetaine dioxygenase'}]}, ...
    'grRules',{[model.grRules(source);{'BBOX1'}]},'rules',{[model.rules(source);{''}]}, ...
    'genes',{model.genes});
currency=ismember(lower(regexprep(ids,'\[(in|cyt)\]$','')),defaultCurrencyIDs());
mem=forwardMembranes(A,B,ids,low,high,present,ni+no+(1:nt),currency);
enzyme=[(1:ni+no)';bbox];
rx=enzyme(high(enzyme)>0);direction=ones(numel(rx),1);
U=A(:,rx);V=B(:,rx);parts=cell(numel(rx),1);scale=nan(numel(rx),1);
oneIn=parts;oneOut=parts;to=cell(numel(ids),1);from=to;
for o=1:numel(rx)
    parts{o}=find(U(:,o)+V(:,o)>1e-8&~currency);
    [s,ok]=primitiveReactionScale(U(:,o),V(:,o));
    if ~ok,continue;end
    scale(o)=s;
    a=s*U(:,o);b=s*V(:,o);
    oneIn{o}=find(abs(a-1)<1e-8&b<1e-8&~currency);
    oneOut{o}=find(abs(b-1)<1e-8&a<1e-8&~currency);
    if rx(o)==bbox
        % Gamma-butyrobetaine is supplied. Search 2-oxoglutarate as the
        % signal-responsive substrate of carnitine synthesis.
        oneIn{o}=bboxIn(2);
    end
    for i=reshape(oneIn{o},1,[]),from{i}(end+1)=o;end
    for i=reshape(oneOut{o},1,[]),to{i}(end+1)=o;end
end
ctx=struct('ids',ids,'names',names,'model',projected,'rx',rx,'direction',direction, ...
    'A',U,'B',V,'scale',scale,'known',present(rx),'hasEC',~cellfun(@isempty,codes(rx)), ...
    'ec',{codes},'genes',{genes},'currency',currency,'parts',{parts}, ...
    'oneIn',{oneIn},'oneOut',{oneOut},'from',{from},'to',{to});
assert(all(ctx.direction==1),'Anderson:Direction','An enzyme orientation is not forward.');
ctx.reportContext=struct('model',projected,'R',A,'P',B,'codes',{codes});
% Use gross sides so that even a reaction with zero net AMP turnover
% is excluded from the branch stages. Block 0 has its own graph.
ctx.branchAMP=poolIndex(ids,["amp[cyt]","amp[in]"]);
ctx.branchAllows=~full(any(U(ctx.branchAMP,:)+V(ctx.branchAMP,:)>1e-8,1))';
% Keep every forward orientation at the same index for report and join
% lookups. Only Block 0 gets the extra reverse columns and uses their graph.
outside=(ni+(1:no))';
reverse=outside(low(outside)<0&present(outside));
reverseParts=cell(numel(reverse),1);
for j=1:numel(reverse)
    reverseParts{j}=find(A(:,reverse(j))+B(:,reverse(j))>1e-8&~currency);
end
inputCtx=struct('ids',ids,'names',names,'model',projected,'rx',[rx;reverse], ...
    'direction',[direction;-ones(numel(reverse),1)],'A',[U B(:,reverse)],'B',[V A(:,reverse)], ...
    'known',[present(rx);present(reverse)],'currency',currency,'parts',{[parts;reverseParts]}, ...
    'reportContext',ctx.reportContext);
end


function indices=poolIndex(ids,requested)
[ok,indices]=ismember(requested,ids);
assert(all(ok),'Anderson:Model','Missing required IDs: %s.',joinText(requested(~ok),', '));
end


function [branches,T,scan]=joinTriggeredArms(slow,fast,mem,SL,FL,campRoutes,dagRoutes,inputCtx,ctx,cfg)
branches=struct('slow',{},'fast',{},'campRoute',{},'dagRoute',{},'rx',{}, ...
    'parts',{},'controlledRx',{},'mem',{});
rows=cell(0,12);scan=searchCount("dual_input_pairs");
for i=1:height(SL)
    s=slow(SL.RailID(i));camp=campRoutes(SL.RouteID(i));
    slowRx=[ctx.rx(s.path(:));inputCtx.rx(camp.path(:))];
    slowParts=union(s.parts,camp.parts);
    for j=1:height(FL)
        if scan.Tests>=cfg.maxBranchPairTests||numel(branches)>=cfg.maxBranchPairs
            scan.LimitReached=true;break;
        end
        scan.Tests=scan.Tests+1;
        f=fast(FL.RailID(j));dag=dagRoutes(FL.RouteID(j));t=mem(FL.MembraneIndex(j));
        fastRx=[ctx.rx(f.path(:));inputCtx.rx(dag.path(:));t.rx];
        fastParts=union(t.parts,union(f.parts,dag.parts));
        controlledRx=ctx.rx([s.path(:);f.path(:)]);
        if any(ismember(slowRx,fastRx))||~isempty(intersect(slowParts,fastParts)) ...
                ||~controlsOK(controlledRx,ctx),continue;end
        branches(end+1)=struct('slow',s.id,'fast',f.id,'campRoute',SL.RouteID(i), ...
            'dagRoute',FL.RouteID(j),'rx',[slowRx;fastRx],'parts',union(slowParts,fastParts), ...
            'controlledRx',controlledRx,'mem',t); %#ok<AGROW>
        rows(end+1,:)={numel(branches),s.id,f.id,SL.RouteID(i),FL.RouteID(j),ctx.ids(s.input), ...
            ctx.ids(t.outer),ctx.ids(f.input),ctx.model.nativeID(t.rx),t.direction, ...
            numel(s.path),numel(f.path)}; %#ok<AGROW>
    end
    if scan.LimitReached,break;end
end
scan.Kept=numel(branches);
T=cellTable(rows,{'BranchPairID','SlowRailID','FastRailID','CAMPRouteID','DAGRouteID', ...
    'CytosolicSInput','CytosolicFCarrier','EnclosedFInput','InputTransportReactionID', ...
    'InputTransportDirection','SlowReactions','FastReactions'}, ...
    {'double','double','double','double','double','string','string','string','string','double','double','double'});
end

function writeInnerReport(file,ctx,motif,scaffold,slow,fast,mem,branches,D,counters,neurons,C,N, ...
    campRoutes,dagRoutes,SL,FL,outputs,links,complete,joinCapped,cfg)
[fid,message]=fopen(file,'wt','n','UTF-8');
assert(fid>=0,'Anderson:Report','Could not open %s: %s',file,message);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
report(fid,'INDEPENDENT cAMP AND DAG INPUTS -> S/F -> ANDERSON -> COUNTER -> NEURON -> GLUTATHIONE');
report(fid,'cAMP and DAG are cytosolic boundary signals. Block 0S supplies S in the cytosol.');
report(fid,'Block 0F supplies a separate carrier that crosses the inner membrane into F.');
report(fid,'S and F are forward only and AMP-free. Block 0S may use AMP. Block 0F excludes AMP.');
report(fid,'The two Block 0 connectors may use model-permitted reverse cytosolic enzyme reactions.');
report(fid,sprintf('S uses %d reactions and F uses %d reactions, including their respective sinks.', ...
    cfg.slowBranchReactions,cfg.fastBranchReactions));
report(fid,sprintf('Connector bounds | cAMP to S %d reactions | DAG to F %d reactions before transport.', ...
    cfg.maxSteps,cfg.maxFastConnectorSteps));
step2Section(fid,'SEARCH COUNTS');
report(fid,sprintf('S arms %d | with cAMP %d | F arms %d | with DAG %d | isolated dual-input pairs %d.', ...
    numel(slow),numel(unique(SL.RailID)),numel(fast),numel(unique(FL.RailID)),numel(branches)));
report(fid,sprintf('Counter/neuron matches %d | complete designs %d | output join cap reached %d.', ...
    height(D),height(complete),joinCapped));
report(fid,'The two 08 coverage CSVs record membrane availability, graph distance, balance tests and search caps.');
printCounterSummary(fid,C,N);

if ~isempty(branches)
    if ~isempty(complete)
        costs=arrayfun(@(k)numel(campRoutes(k).path),complete.CAMPRouteID) ...
            +arrayfun(@(k)numel(dagRoutes(k).path),complete.DAGRouteID) ...
            +arrayfun(@(k)numel(outputs(k).path),complete.OutputRouteID);
        [~,order]=sort(costs);
    else
        order=unique([D.BranchPairID(:);(1:numel(branches))'],'stable');
    end
    for rank=1:min(10,numel(order))
        g=[];c=[];n=[];nr=N([],:);cid=0;
        if isempty(complete)
            k=order(rank);d=find(D.BranchPairID==k,1);
        else
            v=complete(order(rank),:);d=v.Stage7DesignID;
            k=D.BranchPairID(d);g=outputs(v.OutputRouteID);
        end
        b=branches(k);
        if ~isempty(d)
            nn=D.NeuronID(d);n=neurons(nn);c=counters(n.counter);cid=C.CounterID(n.counter);nr=N(nn,:);
            if isempty(g)
                for j=reshape(links.OutputRouteID(links.NeuronID==N.NeuronID(nn)),1,[])
                    trial=outputs(j);
                    if ~any(ismember(ctx.rx(trial.path),b.rx))&&isempty(intersect(trial.parts,b.parts))
                        g=trial;break;
                    end
                end
            end
        end
        printInnerCandidate(fid,rank,ctx,motif,scaffold,slow(b.slow),fast(b.fast),b.mem, ...
            campRoutes(b.campRoute),dagRoutes(b.dagRoute),c,cid,n,nr,g,~isempty(complete));
    end
else
    report(fid,'No isolated dual-input S/F pair was retained. The candidate sections below show arms individually.');
    rank=0;
    for k=reshape(unique(SL.RailID,'stable'),1,[])
        j=find(SL.RailID==k,1);rank=rank+1;
        printInnerCandidate(fid,rank,ctx,motif,scaffold,slow(k),[],[], ...
            campRoutes(SL.RouteID(j)),[],[],0,[],N([],:),[],false);
        if rank==5,break;end
    end
    countF=0;
    for k=reshape(unique(FL.RailID,'stable'),1,[])
        j=find(FL.RailID==k,1);rank=rank+1;countF=countF+1;
        printInnerCandidate(fid,rank,ctx,motif,scaffold,[],fast(k),mem(FL.MembraneIndex(j)), ...
            [],dagRoutes(FL.RouteID(j)),[],0,[],N([],:),[],false);
        if countF==5,break;end
    end
end
end

function printInnerCandidate(fid,k,ctx,motif,T,s,f,mem,camp,dag,c,cid,n,N,output,complete)
status="PARTIAL CANDIDATE";
if complete,status="COMPLETE STRUCTURAL CIRCUIT";end
step2Section(fid,sprintf('CANDIDATE %d | %s',k,status));
r=ctx.reportContext;
r.signalIndices=[motif.I motif.S motif.F motif.SFeed motif.FFeed];
r.signalLabels=["I","m_Sd","m_Fd","m_S_feed","m_F_feed"];
if ~isempty(s)
    [ix,sl,sr]=labelConversions(s.trace,"m_in_S","m_S","r_S");
    r.signalIndices=[r.signalIndices ix];r.signalLabels=[r.signalLabels sl];
end
if ~isempty(f)
    [ix,fl,fr]=labelConversions(f.trace,"m_in_F","m_F","r_F");
    r.signalIndices=[r.signalIndices ix mem.outer];r.signalLabels=[r.signalLabels fl "m_in_F_cyt"];
end
if ~isempty(camp)
    mid=camp.trace(2:end-1);r.signalIndices=[r.signalIndices camp.start mid];
    r.signalLabels=[r.signalLabels "cAMP" numberedLabels("m_B0S_",numel(mid))];
end
if ~isempty(dag)
    mid=dag.trace(2:end-1);r.signalIndices=[r.signalIndices dag.start mid];
    r.signalLabels=[r.signalLabels "DAG" numberedLabels("m_B0F_",numel(mid))];
end
if ~isempty(n)
    tr=poolIndex(ctx.ids,split(string(N.MetabolitePath)," -> "));
    [ix,nl,nr]=labelConversions(tr(:)',"m_Nin_1","m_N","r_N");
    r.signalIndices=[r.signalIndices ix tr(1) tr(end)];
    r.signalLabels=[r.signalLabels nl "m_c" "m_out"];
end
if ~isempty(output)
    mid=output.trace(2:end-1);
    r.signalIndices=[r.signalIndices mid output.target];
    r.signalLabels=[r.signalLabels numberedLabels("m_GSHmid_",numel(mid)) "m_GSH"];
end
report(fid,'SIGNAL METABOLITE MAP');
for label=reshape(unique(r.signalLabels,'stable'),1,[])
    i=r.signalIndices(find(r.signalLabels==label,1));
    step2Signal(fid,label,i,r.model);
end
step2Section(fid,'BLOCK 0S: cAMP TO m_in_S');
if isempty(camp)
    report(fid,'  No cAMP-to-S connector is assigned to this candidate.');
else
    printInterfaceBlock(fid,camp,"r_CAMP",ctx,r,false);
end
step2Section(fid,'BLOCK 0F: DAG TO m_in_F');
if isempty(dag)
    report(fid,'  No DAG-to-F connector is assigned to this candidate.');
else
    printInterfaceBlock(fid,dag,"r_DAG",ctx,r,false);
    step2PrintReaction(fid,'r_T_in_F',mem.rx,mem.direction,r);
end
step2Section(fid,'FAST AND SLOW BRANCHES');
if ~isempty(s)
    report(fid,sprintf('  Cytosolic S arm | %d reactions including its sink.',numel(s.path)));
    printReportPath(fid,s.path,sr,ctx,r);
end
if ~isempty(f)
    report(fid,sprintf('  Enclosed F arm | %d reactions including its sink.',numel(f.path)));
    printReportPath(fid,f.path,fr,ctx,r);
end
step2Section(fid,'ANDERSON CANCELLER: INNER TRANSPORT AND CORE');
for j=1:height(T)
    step2PrintReaction(fid,T.Role(j),T.Index(j),T.Direction(j),r);
    if isfinite(T.CoreFluxMultiplier(j)),report(fid,sprintf('  Core flux multiplier per normalized turnover: %.9g',T.CoreFluxMultiplier(j)));end
end
step2Section(fid,'COUNTER AND ONE CONSUMING NEURON');
if isempty(n)
    report(fid,'  No counter/neuron combination is assigned to this candidate.');
else
    printCounterNeuronPath(fid,c,n,cid,N,nr,ctx,r);
end
step2Section(fid,'OUTPUT BLOCK: m_Nd_1 TO REDUCED GLUTATHIONE');
if isempty(output)
    report(fid,'  No isolated glutathione connector is assigned to this candidate.');
else
    printInterfaceBlock(fid,output,"r_GSH",ctx,r,true);
end
end


function printCounterSummary(fid,C,N)
step2Section(fid,'FORWARD COUNTERS AND NEURON SEARCH');
report(fid,sprintf('Counter candidates: %d. Neurons with an independent drain: %d. Neurons whose entry drains C: %d.', ...
    height(C),sum(N.DrainMode=="IndependentDrain"),sum(N.DrainMode=="NeuronEntryDrain")));
for k=1:height(C)
    drain=string(C.LeakReactionID(k));
    if C.DrainMode(k)=="NeuronEntryDrain"
        drain=joinText(unique(N.CounterDrainReactionID(N.CounterID==C.CounterID(k)),'stable'),'; ');
    end
    report(fid,sprintf('  Counter %d | C=%s | formation %s | %s: %s | neurons: %d.', ...
        C.CounterID(k),C.C_ID(k),C.FormationReactionID(k),C.DrainMode(k),drain, ...
        nnz(N.CounterID==C.CounterID(k))));
end
end

function printCounterNeuronPath(fid,c,n,cid,N,neuronLabels,ctx,r)
report(fid,sprintf('  Forward counter %d and neuron %d. Counter drain mode: %s.',cid,N.NeuronID,N.DrainMode));
labels=["r_c","r_cr"];
printReportPath(fid,c.path,labels(1:numel(c.path)),ctx,r);
if c.mode=="NeuronEntryDrain"
    report(fid,sprintf('  %s also drains C. Combine that consumption in one rate term.',neuronLabels(1)));
end
printReportPath(fid,n.path,neuronLabels,ctx,r);
end



function [rails,scan,audit,depthTable]=findBranchRails(target,motif,ctx,cfg,role,armLength)
rails=struct('id',{},'input',{},'trace',{},'signal',{},'path',{},'parts',{});
scan=searchCount(role+"_branch_rail");
delta=ctx.B(target,:)-ctx.A(target,:);
terminal=find(abs(delta)>1e-8);
auditRows=cell(0,9);passes=[];sinks=[];
for o=reshape(terminal,1,[])
    overlap=setdiff(intersect(ctx.parts{o},motif.parts),target);
    kind="terminal_producer";primitive=ismember(target,ctx.oneOut{o});
    if delta(o)<0
        kind="independent_sink";primitive=ismember(target,ctx.oneIn{o});
    end
    status="eligible";
    if ~ctx.branchAllows(o),status="branch_amp_excluded";
    elseif ~isempty(overlap),status="overlap_with_saved_motif";
    elseif ismember(ctx.rx(o),motif.rx),status="reuses_saved_reaction";
    elseif ~ctx.hasEC(o),status="EC_unresolved";
    elseif ~primitive,status="not_primitive_single_signal_conversion";
    elseif kind=="terminal_producer",passes(end+1)=o; %#ok<AGROW>
    else,sinks(end+1)=o; %#ok<AGROW>
    end
    auditRows(end+1,:)={role,ctx.ids(target),kind,rxText(o,ctx),ctx.direction(o), ...
        eqText(o,ctx),joinText(ctx.ec{ctx.rx(o)},';'),joinText(ctx.ids(overlap),';'),status}; %#ok<AGROW>
end
audit=cellTable(auditRows,{'Arm','SignalID','Role','ReactionID','Direction','Equation','ECs','SharedWithMotif','Status'}, ...
    {'string','string','string','string','double','string','string','string','string'});

% Work backward from each audited sink. All states contain the sink as the
% last reaction, so each upstream extension uses one more conversion.
frontier=struct('trace',{},'path',{},'parts',{});
if ~isempty(passes)
    for sink=sinks
        frontier(end+1)=struct('trace',target,'path',sink,'parts',ctx.parts{sink}); %#ok<AGROW>
    end
end
depthRows=cell(armLength-1,11);
for d=1:armLength-1
    next=frontier([]);tests=0;kept=0;testCap=false;stateCap=false;railCap=false;
    for k=1:numel(frontier)
        state=frontier(k);
        node=state.trace(1);allowed=[];producers=ctx.to{node};
        if d==1,allowed=target;producers=passes;end
        producers=producers(ctx.branchAllows(producers));
        for o=reshape(producers,1,[])
            if tests>=cfg.maxBranchTestsPerDepth,testCap=true;break;end
            tests=tests+1;
            if ~ctx.hasEC(o)||~isolated(o,motif.rx,motif.parts,allowed,ctx) ...
                    ||~isolated(o,ctx.rx(state.path),state.parts,node,ctx),continue;end
            path=[o state.path];
            if ~controlsOK(ctx.rx(path),ctx),continue;end
            parts=union(ctx.parts{o},state.parts);
            for input=reshape(setdiff(ctx.oneIn{o},state.trace,'stable'),1,[])
                trace=[input state.trace];
                if d+1==armLength
                    if kept<cfg.maxBranchRailsPerDepth
                        rails(end+1)=struct('id',numel(rails)+1,'input',input,'trace',trace,'signal',target, ...
                            'path',path,'parts',parts); %#ok<AGROW>
                        kept=kept+1;
                    else
                        railCap=true;
                    end
                end
                % Keep searching deeper even if the output cap for this
                % length is hit. The queue has its own explicit bound.
                if d+1<armLength
                    if numel(next)<cfg.maxBranchStatesPerDepth
                        next(end+1)=struct('trace',trace,'path',path,'parts',parts); %#ok<AGROW>
                    else
                        stateCap=true;
                    end
                end
            end
        end
        if testCap,break;end
    end
    scan.Tests=scan.Tests+tests;
    scan.LimitReached=scan.LimitReached||testCap||stateCap||railCap;
    depthRows(d,:)={role,ctx.ids(target),d,d+1,numel(passes),numel(sinks), ...
        numel(frontier),tests,kept,testCap||stateCap,railCap};
    frontier=next;
end
scan.Kept=numel(rails);
depthTable=cellTable(depthRows,{'Arm','SignalID','ConversionCount','TotalReactionsWithSink', ...
    'TerminalProducers','IndependentSinks','InputPathStates','Tests','RailsRetained', ...
    'PathSearchCapReached','RailOutputCapReached'}, ...
    {'string','string','double','double','double','double','double','double','double','logical','logical'});
end



function T=describeBranchRails(slow,fast,ctx)
rows=cell(0,12);
for role=["S","F"]
    rails=slow;if role=="F",rails=fast;end
    for k=1:numel(rails)
        r=rails(k);
        rows(end+1,:)={role,k,ctx.ids(r.input),ctx.ids(r.signal),numel(r.path)-1,numel(r.path), ...
            joinText(ctx.ids(r.trace),' -> '),rxText(r.path,ctx),dirText(r.path,ctx), ...
            eqText(r.path,ctx),rxText(r.path(end),ctx),all(ctx.known(r.path))}; %#ok<AGROW>
    end
end
T=cellTable(rows,{'Arm','RailID','InputID','SignalID','ConversionCount','TotalReactionsWithSink', ...
    'MetabolitePath','ReactionIDs','Directions','Equations','SinkReactionID','GrossKnown'}, ...
    {'string','double','string','string','double','double','string','string','string','string','string','logical'});
end



function [T,scan]=joinDesigns(branches,neurons,counters,ctx,cfg)
scan=searchCount("complete_design");rows=cell(0,5);
for b=1:numel(branches)
    branch=branches(b);
    for n=1:numel(neurons)
        if scan.Tests>=cfg.maxDesignTests||size(rows,1)>=cfg.maxDesigns
            scan.LimitReached=true;break;
        end
        scan.Tests=scan.Tests+1;
        neuron=neurons(n);c=counters(neuron.counter);
        downstreamRx=[ctx.rx(c.path(:));ctx.rx(neuron.path(:))];
        rx=[branch.rx(:);downstreamRx];
        enzymeRx=[branch.controlledRx(:);downstreamRx];
        if numel(unique(rx))~=numel(rx)||~isempty(intersect(branch.parts,union(c.parts,neuron.parts))) ...
                ||~controlsOK(enzymeRx,ctx),continue;end
        rows(end+1,:)={size(rows,1)+1,b,neuron.counter,n,ctx.ids(c.output)}; %#ok<AGROW>
    end
    if scan.LimitReached,break;end
end
scan.Kept=size(rows,1);
T=cellTable(rows,{'DesignID','BranchPairID','CounterID','NeuronID','CounterOutputID'}, ...
    {'double','double','double','double','string'});
end



function [counters,C,neurons,N,formationAudit,coverage,entryAudit,scan]=findCounterNeuronPairs(motif,ctx,cfg)
counters=struct('output',{},'path',{},'parts',{},'mode',{});
neurons=struct('counter',{},'path',{},'parts',{});
counterRows=cell(0,13);neuronRows=cell(0,14);
formationRows=cell(0,8);coverageRows=cell(0,10);entryRows=cell(0,10);
scan=searchCount("counter");leakTests=0;independentKept=0;
orientations=find(ctx.A(motif.I,:)-ctx.B(motif.I,:)>1e-8);
for o=reshape(orientations,1,[])
    scan.Tests=scan.Tests+1;
    products=[];
    status="eligible_single_I_formation";
    shared=setdiff(intersect(ctx.parts{o},motif.parts),motif.I);
    if ~ctx.known(o),status="gross_unknown";
    elseif ~ismember(motif.I,ctx.oneIn{o}),status="not_primitive_single_I_consumption";
    elseif ismember(ctx.rx(o),motif.rx),status="reuses_saved_reaction";
    elseif ~isempty(shared),status="overlap_with_saved_motif";
    else
        products=find(ctx.B(:,o)>1e-8&ctx.A(:,o)<1e-8&~ctx.currency);
        if isempty(products),status="no_distinct_counter_product";end
    end
    oldIndependent=independentKept;
    oldCount=numel(counters);
    for c=reshape(products,1,[])
        formation=struct('output',c,'path',o,'parts',ctx.parts{o},'mode',"NeuronEntryDrain");
        [entries,baseAudit]=neuronEntries(formation,motif,ctx);
        foundIndependent=false;
        leaks=ctx.from{c};
        for leak=reshape(leaks(ctx.known(leaks)),1,[])
            if leakTests>=cfg.maxCounterLeakTests||independentKept>=cfg.maxCounters
                scan.LimitReached=true;break;
            end
            leakTests=leakTests+1;
            if ~isolated(leak,motif.rx,motif.parts,[],ctx) ...
                    ||~isolated(leak,ctx.rx(o),formation.parts,c,ctx) ...
                    ||~controlsOK(ctx.rx([o leak]),ctx),continue;end
            candidate=struct('output',c,'path',[o leak], ...
                'parts',union(formation.parts,ctx.parts{leak}),'mode',"IndependentDrain");
            [starts,entryCheck]=entriesWithDrain(entries,baseAudit,candidate,ctx);
            [paths,sc]=scanNeuron(starts,candidate,motif,ctx,cfg);
            recordCandidate(candidate,paths,sc,entryCheck,true);
            foundIndependent=foundIndependent||~isempty(paths);
            independentKept=independentKept+1;
        end
        if ~foundIndependent
            % The first conversion consumes C and is stored only in the
            % neuron path. The counter path stores only its formation.
            [paths,sc]=scanNeuron(entries,formation,motif,ctx,cfg);
            recordCandidate(formation,paths,sc,baseAudit,~isempty(paths));
        end
        if scan.LimitReached,break;end
    end
    if status=="eligible_single_I_formation"&&independentKept==oldIndependent&&~scan.LimitReached
        status="no_independent_counter_leak";
    end
    formationRows(end+1,:)={rxText(o,ctx),ctx.direction(o),eqText(o,ctx), ...
        joinText(ctx.ids(shared),';'),joinText(ctx.ids(products),';'),independentKept-oldIndependent, ...
        status,numel(counters)-oldCount-(independentKept-oldIndependent)}; %#ok<AGROW>
    if scan.LimitReached,break;end
end
scan.Kept=numel(counters);
scan.Tests=scan.Tests+leakTests;
C=cellTable(counterRows,{'CounterID','I_ID','C_ID','FormationReactionID','FormationDirection', ...
    'FormationEquation','FormationPrimitiveScale','C_GainPerPrimitiveEvent', ...
    'LeakReactionID','LeakDirection','LeakEquation','HasIndependentLeak','DrainMode'}, ...
    {'double','string','string','string','double','string','double','double', ...
    'string','double','string','logical','string'});
N=cellTable(neuronRows,{'NeuronID','CounterID','InputC_ID','NeuronOutputID','ConversionCount', ...
    'ConversionReactionIDs','ConversionDirections','MetabolitePath','ConversionEquations', ...
    'OutputRemovalReactionID','OutputRemovalDirection','OutputRemovalEquation', ...
    'DrainMode','CounterDrainReactionID'}, ...
    {'double','double','string','string','double','string','string','string','string','string','double','string','string','string'});
formationAudit=cellTable(formationRows,{'ReactionID','Direction','Equation','SharedOutsideI','Products', ...
    'CounterCandidates','Status','NeuronEntryDrainCounterCandidates'}, ...
    {'string','double','string','string','string','double','string','double'});
coverage=cellTable(coverageRows,{'CounterID','InputC_ID','PathStates','NeuronCandidates', ...
    'StateLimitReached','CandidateLimitReached','DrainMode','FormationReactionID', ...
    'IndependentDrainReactionID','EligibleFirstTransitions'}, ...
    {'double','string','double','double','logical','logical','string','string','string','double'});
entryAudit=cellTable(entryRows,{'CounterID','InputC_ID','DrainMode','FormationReactionID', ...
    'IndependentDrainReactionID','EntryReactionID','EntryEquation','ForwardProducts', ...
    'OtherSharedMetabolites','Status'}, ...
    {'double','string','string','string','string','string','string','string','string','string'});

    function recordCandidate(option,found,counts,firstAudit,keep)
        form=option.path(1);port=option.output;independent=numel(option.path)==2;
        drainID="";drainEq="";drainDirection=0;
        if independent
            drainID=rxText(option.path(2),ctx);drainEq=eqText(option.path(2),ctx);
            drainDirection=ctx.direction(option.path(2));
        end
        cid=0;
        if keep
            counters(end+1)=option;
            cid=numel(counters);
            counterRows(end+1,:)={cid,ctx.ids(motif.I),ctx.ids(port),rxText(form,ctx), ...
                ctx.direction(form),eqText(form,ctx),ctx.scale(form),full(ctx.B(port,form))*ctx.scale(form), ...
                drainID,drainDirection,drainEq,independent,option.mode};
        end
        coverageRows(end+1,:)={cid,ctx.ids(port),counts.states,numel(found), ...
            counts.stateLimit,counts.candidateLimit,option.mode,rxText(form,ctx),drainID,counts.entries};
        for j=1:size(firstAudit,1)
            entryRows(end+1,:)=[{cid,ctx.ids(port),option.mode,rxText(form,ctx),drainID},firstAudit(j,:)];
        end
        for j=1:numel(found)
            rail=found(j);reactionPath=[rail.path rail.sink];
            neurons(end+1)=struct('counter',cid,'path',reactionPath, ...
                'parts',union(rail.parts,ctx.parts{rail.sink}));
            effectiveDrain=drainID;
            if ~independent,effectiveDrain=rxText(rail.path(1),ctx);end
            neuronRows(end+1,:)={numel(neurons),cid,ctx.ids(port),ctx.ids(rail.trace(end)),numel(rail.path), ...
                rxText(rail.path,ctx),dirText(rail.path,ctx),joinText(ctx.ids(rail.trace),' -> '), ...
                eqText(rail.path,ctx),rxText(rail.sink,ctx),ctx.direction(rail.sink),eqText(rail.sink,ctx), ...
                option.mode,effectiveDrain};
        end
    end
end


function [entries,audit]=neuronEntries(formation,motif,ctx)
port=formation.output;
pool=union(motif.parts,formation.parts);
used=[motif.rx;ctx.rx(formation.path(:))];
entries=struct('path',{},'trace',{},'parts',{},'auditRow',{});
audit=cell(0,5);
for o=reshape(find(ctx.A(port,:)-ctx.B(port,:)>1e-8),1,[])
    shared=setdiff(intersect(ctx.parts{o},pool),port);
    products=setdiff(ctx.oneOut{o},port);
    status="eligible_entry";
    if ismember(ctx.rx(o),used),status="reaction_reused";
    elseif ~isempty(shared),status="additional_metabolite_overlap";
    elseif ~ctx.hasEC(o),status="EC_unresolved";
    elseif ~ismember(port,ctx.oneIn{o}),status="not_single_C_consumption";
    elseif isempty(products),status="no_primitive_signal_product";
    elseif ~controlsOK(ctx.rx([formation.path o]),ctx),status="EC_or_gene_conflict";
    else
        for next=reshape(products,1,[])
            entries(end+1)=struct('path',o,'trace',[port next], ...
                'parts',ctx.parts{o},'auditRow',size(audit,1)+1); %#ok<AGROW>
        end
    end
    audit(end+1,:)={rxText(o,ctx),eqText(o,ctx),joinText(ctx.ids(products),';'), ...
        joinText(ctx.ids(shared),';'),status}; %#ok<AGROW>
end
if isempty(audit),audit={"","","","","no_forward_C_consumer"};end
end


function [entries,audit]=entriesWithDrain(entries,audit,counter,ctx)
leak=counter.path(2);port=counter.output;
keep=true(1,numel(entries));
for k=1:numel(entries)
    o=entries(k).path;row=entries(k).auditRow;
    shared=setdiff(intersect(ctx.parts{o},ctx.parts{leak}),port);
    if ctx.rx(o)==ctx.rx(leak)
        audit{row,5}="reserved_as_independent_drain";keep(k)=false;
    elseif ~isempty(shared)
        audit{row,4}=joinText(ctx.ids(shared),';');
        audit{row,5}="overlap_with_independent_drain";keep(k)=false;
    elseif ~controlsOK(ctx.rx([counter.path o]),ctx)
        audit{row,5}="EC_or_gene_conflict_with_drain";keep(k)=false;
    end
end
entries=entries(keep);
end


function [paths,sc]=scanNeuron(entries,counter,motif,ctx,cfg)
% The entry scan enforces one-copy consumption of C. Later steps share
% only their current signal with earlier neuron steps.
paths=struct('path',{},'trace',{},'parts',{},'sink',{});
pool=union(motif.parts,counter.parts);
control=ctx.rx(counter.path(:));used=[motif.rx;control];
sc=struct('states',1,'stateLimit',numel(entries)>=cfg.maxNeuronPathStates, ...
    'candidateLimit',false,'entries',numel(entries));
queue=entries(1:min(numel(entries),cfg.maxNeuronPathStates-1));head=1;
while head<=numel(queue)
    state=queue(head);head=head+1;sc.states=sc.states+1;
    node=state.trace(end);depth=numel(state.path);
    usedHere=[used;ctx.rx(state.path(:))];
    newRx=[control;ctx.rx(state.path(:))];
    if depth>=cfg.neuronMinDepth
        for o=ctx.from{node}
            if ~ctx.hasEC(o)||~isolated(o,usedHere,pool,[],ctx) ...
                    ||~isolated(o,[],state.parts,node,ctx) ...
                    ||~controlsOK([newRx;ctx.rx(o)],ctx),continue;end
            if numel(paths)>=cfg.maxNeuronsPerCounter,sc.candidateLimit=true;return;end
            paths(end+1)=struct('path',state.path,'trace',state.trace, ...
                'parts',state.parts,'sink',o); %#ok<AGROW>
        end
    end
    if depth>=cfg.neuronMaxDepth,continue;end
    for o=ctx.from{node}
        if ~ctx.hasEC(o)||~isolated(o,usedHere,pool,[],ctx) ...
                ||~isolated(o,[],state.parts,node,ctx) ...
                ||~controlsOK([newRx;ctx.rx(o)],ctx),continue;end
        for next=reshape(setdiff(ctx.oneOut{o},state.trace),1,[])
            if numel(queue)>=cfg.maxNeuronPathStates-1,sc.stateLimit=true;break;end
            queue(end+1)=struct('path',[state.path o],'trace',[state.trace next], ...
                'parts',union(state.parts,ctx.parts{o}),'auditRow',state.auditRow); %#ok<AGROW>
        end
    end
end
end


function ok=isolated(o,previousRx,previousParts,shared,ctx)
ok=~ismember(ctx.rx(o),previousRx) ...
    &&isempty(setdiff(intersect(ctx.parts{o},previousParts),shared));
end



function ok=controlsOK(rx,ctx)
% Retain the original distinct-EC and no-shared-known-gene checks for
% controlled reactions. Counter EC annotations may be unresolved.
sets=ctx.ec(rx);sets=sets(~cellfun(@isempty,sets));
[~,ok]=distinctBranchECs(sets,true);
if ~ok,return;end
seen=strings(0,1);
for j=reshape(rx,1,[])
    if any(ismember(ctx.genes{j},seen)),ok=false;return;end
    seen=union(seen,ctx.genes{j});
end
end



function s=searchCount(stage)
s=struct('Search',stage,'Tests',0,'Kept',0,'LimitReached',false);
end



function s=rxText(path,ctx)
s=joinText(ctx.names(ctx.rx(path)),';');
end



function s=dirText(path,ctx)
s=joinText(string(ctx.direction(path)),';');
end



function s=eqText(path,ctx)
parts=strings(numel(path),1);
for k=1:numel(path)
    o=path(k);
    parts(k)=equation(ctx.A(:,o),ctx.B(:,o),ctx.model);
end
s=joinText(parts,' | ');
end

% Model-loading and EC helpers reused from the earlier search files.


function root = addCodeParent()
% Inline version of the attached addingPathParentFolderByName helper.
root=pwd;
for start={pwd,fileparts(mfilename('fullpath'))}
    base=start{1};
    while ~isempty(base)
        [up,nm]=fileparts(base);
        if strcmpi(nm,'code')
            root=base;
            addpath(genpath(root));
            return;
        end
        if isempty(up)||strcmp(up,base),break;end
        base=up;
    end
end
end



function model = normalizeModel(model)
assert(isfield(model,'S') && isfield(model,'mets') && isfield(model,'rxns'), ...
    'Anderson:Model','Model must contain S, mets and rxns.');
model.mets=cellstr(string(model.mets(:))); model.rxns=cellstr(string(model.rxns(:)));
[m,n]=size(model.S);
assert(m==numel(model.mets) && n==numel(model.rxns),'Anderson:Dimensions','S dimensions mismatch.');
assert(numel(unique(model.mets))==m && numel(unique(model.rxns))==n, ...
    'Anderson:IDs','Model metabolite and reaction IDs must be unique.');
assert(all(isfinite(nonzeros(model.S))),'Anderson:Stoichiometry','Nonfinite stoichiometry.');
model.S=sparse(model.S);
assert(isfield(model,'lb') && isfield(model,'ub'),'Anderson:Bounds','Model needs explicit lb and ub.');
model.lb=model.lb(:); model.ub=model.ub(:);
assert(numel(model.lb)==n && numel(model.ub)==n && all(model.lb<=model.ub) ...
    && ~any(isnan(model.lb)|isnan(model.ub)),'Anderson:Bounds','Invalid reaction bounds.');
for key={'rxnNames','grRules','rules'}
    if ~isfield(model,key{1}), model.(key{1})=repmat({''},n,1); end
    assert(numel(model.(key{1}))==n,'Anderson:Annotation','%s size mismatch.',key{1});
    model.(key{1})=cellstr(string(model.(key{1})(:)));
end
if ~isfield(model,'genes'), model.genes=cell(0,1); end
end



function [base,comp,layout,metadata] = readModelLayout(model,path)
% Preserve model species; canonical BaseID is used ONLY for cargo matching
% and currency filtering. Different compartments never share a state index.
ids=string(model.mets(:)); [~,comp]=splitCompartments(ids);metadata=[];
source=repmat("identifier_suffix",numel(ids),1);source(comp=="")="unresolved";
modelName="unspecified";
for key={'modelName','description'}
    if isfield(model,key{1})
        value=string(model.(key{1}));
        if isscalar(value) && ~ismissing(value) && value~="",modelName=value;break;end
    end
end
if isfield(model,'metComps') && isfield(model,'comps') && numel(model.metComps)==numel(ids)
    labels=string(model.comps(:));ix=full(model.metComps(:));
    valid=isfinite(ix)&ix==floor(ix)&ix>=1&ix<=numel(labels);
    comp(valid)=labels(ix(valid));source(valid)="model.metComps/model.comps";
end
if ~isempty(path) && endsWith(lower(string(path)),[".xml",".sbml"])
    try
        metadata=readSBMLNative(path);
        if metadata.modelName~="",modelName=metadata.modelName;end
        for k=1:numel(metadata.speciesIDs)
            i=uniqueIDMatch(metadata.speciesIDs(k),ids,'M_');
            if isempty(i),continue;end
            value=metadata.speciesCompartments(k);
            if value~="",comp(i)=value;source(i)="SBML_species_compartment";end
        end
    catch ME
        warning('Anderson:Layout','SBML compartment reading unavailable: %s.',ME.message);
    end
end
raw=regexprep(ids,'^M_','');base=raw;
for i=1:numel(ids)
    if comp(i)=="",continue;end
    label=regexptranslate('escape',char(comp(i)));
    base(i)=regexprep(base(i),['(?:\[' label '\]|_' label ')$'],'');
end
% Exact wrapper convention found in the attached model_aux.xml: AUXOS and
% PROTS blocks plus an original organelle code C/M/X/N/R/V/G. Strip only
% those wrappers for chemical identity matching, not arbitrary ID prefixes.
isU=comp=="u";isX=comp=="x";
communityIDs=any(isU)&&any(isX)&&all(startsWith(base(isU),"AUXOS")) ...
    && all(startsWith(base(isX),"PROTS"));
if communityIDs
    base(isU)=regexprep(base(isU),'^AUXOS[CMXNRVG]','');
    base(isX)=regexprep(base(isX),'^PROTS[CMXNRVG]','');
end
layout=struct('modelName',modelName,'communityIDs',communityIDs,'source',source);
end



function [R,P,known,audit,sbmlEC,sbmlBiGG,info] = readGrossStoichiometry(model,path,metadata)
% model.S alone cancels I in I+X -> 2I+W. NEVER invent that hidden catalyst.
% Exact R/P can alternatively be supplied in a model struct under these fields.
R=max(-model.S,0); P=max(model.S,0); n=numel(model.rxns);
if nargin<3,metadata=[];end % reuse the native parse already performed for layout
known=false(n,1); status=repmat("net_only_no_hidden_catalysts_inferred",n,1);
sbmlEC=strings(n,1);sbmlBiGG=strings(n,1);rawIDs=strings(n,1);
info=struct('parsedReactionCount',0,'matchedReactionCount',0,'sourceBiGGCount',0, ...
    'unmatchedReactionExamples',strings(0,1),'error',"",'reader',"native_MATLAB_no_Java");
if isfield(model,'circuitSourceBiGG') && numel(model.circuitSourceBiGG)==n
    sbmlBiGG=string(model.circuitSourceBiGG(:));
end
if isfield(model,'andersonGrossReactants') && isfield(model,'andersonGrossProducts')
    a=sparse(model.andersonGrossReactants); b=sparse(model.andersonGrossProducts);
    assert(isequal(size(a),size(R)) && isequal(size(b),size(P)) && ...
        all(nonzeros(a)>=0) && all(nonzeros(b)>=0) && ...
        all(isfinite(nonzeros(a))) && all(isfinite(nonzeros(b))) && ...
        norm((b-a)-model.S,Inf)<1e-9,'Anderson:Gross','Invalid supplied gross stoichiometry.');
    R=a; P=b; known(:)=true; status(:)="supplied_gross_matrices_net_consistent";
elseif ~isempty(path) && endsWith(lower(string(path)),[".xml",".sbml"])
    try
        if isempty(metadata),metadata=readSBMLNative(path);end
        info.parsedReactionCount=numel(metadata.reactions);
        assert(~isempty(metadata.reactions),'Anderson:XMLReactionNodes', ...
            'The XML reader found no reaction elements; no EC/source-ID search can run.');
        for k=1:numel(metadata.reactions)
            reaction=metadata.reactions(k);id=reaction.id;
            j=uniqueIDMatch(id,string(model.rxns),'R_');
            if isempty(j)
                if numel(info.unmatchedReactionExamples)<5
                    info.unmatchedReactionExamples(end+1,1)=id;
                end
                continue;
            end
            info.matchedReactionCount=info.matchedReactionCount+1;rawIDs(j)=id;
            sbmlEC(j)=joinText(unique(reaction.ec,'stable'),'; ');
            sourceIDs=unique(reaction.bigg,'stable');
            if numel(sourceIDs)==1,sbmlBiGG(j)=sourceIDs(1);end
            [a,ok1]=nativeSBMLSide(reaction.reactantIDs,reaction.reactantCoefficients,model.mets);
            [b,ok2]=nativeSBMLSide(reaction.productIDs,reaction.productCoefficients,model.mets);
            if reaction.grossSupported && ok1 && ok2 && norm((b-a)-model.S(:,j),Inf)<1e-9
                R(:,j)=a; P(:,j)=b; known(j)=true; status(j)="SBML_gross_net_consistent";
            else
                status(j)="SBML_"+reaction.grossStatus+"_unmapped_or_net_mismatch_using_net_only";
            end
        end
    catch ME
        info.error=string(ME.message);
        warning('Anderson:GrossRead','Gross SBML parsing unavailable: %s. Using net topology only.',ME.message);
    end
end
info.sourceBiGGCount=nnz(sbmlBiGG~="");
audit=table(string(model.rxns),known,status,rawIDs,sbmlBiGG, ...
    'VariableNames',{'ReactionID','GrossKnown','Status','RawSBMLReactionID','SourceReactionID'});
end



function [v,ok] = nativeSBMLSide(ids,coefficients,mets)
v=sparse(numel(mets),1);ok=true;
for k=1:numel(ids)
    i=uniqueIDMatch(ids(k),string(mets),'M_');coef=coefficients(k);
    if isempty(i)||~isfinite(coef)||coef<0,ok=false;return;end
    v(i)=v(i)+coef;
end
end



function metadata = readSBMLNative(path)
% Focused SBML metadata reader using MATLAB text operations only. No JVM,
% xmlread, Python process, extra toolbox or network request is required.
% A quote-aware XML tag stream and an element stack keep RDF, sides and
% reaction scopes separate. The COBRA loader remains responsible for model
% loading. Every recovered gross equation must also agree with model.S.
text=fileread(path);
text=regexprep(text,'(?s)<!--.*?-->','');
text=regexprep(text,'(?s)<!\[CDATA\[.*?\]\]>','');
text=regexprep(text,'(?s)<\?.*?\?>','');
assert(isempty(regexpi(text,'<!DOCTYPE\b','once')),'Anderson:NativeXML', ...
    'DOCTYPE/entity declarations are not supported by the native SBML metadata reader.');
tagPattern='<(?:"[^"]*"|''[^'']*''|[^''">])*>';
tags=regexp(text,tagPattern,'match');
template=struct('id',"",'reactantIDs',strings(0,1),'reactantCoefficients',zeros(0,1), ...
    'productIDs',strings(0,1),'productCoefficients',zeros(0,1), ...
    'ec',strings(0,1),'bigg',strings(0,1),'referenceIDs',strings(0,1), ...
    'grossSupported',true,'grossStatus',"constant_explicit");
metadata=struct('modelName',"",'speciesIDs',strings(0,1), ...
    'speciesCompartments',strings(0,1),'reactions',template([]), ...
    'reader',"native_MATLAB_no_Java");
stack=strings(0,1);qualifiedStack=strings(0,1);
current=0;reactionDepth=0;side=0;sideDepth=0;annotationDepth=0;
assignedSymbols=strings(0,1);
for t=1:numel(tags)
    tag=tags{t};head=regexp(tag,'^<\s*/?\s*([A-Za-z_][A-Za-z0-9_.:-]*)','tokens','once');
    if isempty(head),error('Anderson:NativeXML','Unsupported XML markup encountered.');end
    qualified=string(head{1});name=regexprep(qualified,'^.*:','');
    closing=~isempty(regexp(tag,'^<\s*/','once'));
    if closing
        assert(~isempty(stack)&&qualifiedStack(end)==qualified,'Anderson:NativeXML', ...
            'Unbalanced XML element: %s.',qualified);
        depth=numel(stack);
        if current>0&&depth==reactionDepth
            current=0;reactionDepth=0;side=0;sideDepth=0;annotationDepth=0;
        elseif depth==sideDepth
            side=0;sideDepth=0;
        elseif depth==annotationDepth
            annotationDepth=0;
        end
        stack(end)=[];qualifiedStack(end)=[];continue;
    end
    depth=numel(stack)+1;parent="";if ~isempty(stack),parent=stack(end);end
    emptyTag=~isempty(regexp(tag,'/\s*>$','once'));
    if name=="model"&&parent=="sbml"&&numel(stack)==1
        attrs=nativeSBMLAttributes(tag);value=nativeSBMLAttribute(attrs,'name');
        if value=="",value=nativeSBMLAttribute(attrs,'id');end
        metadata.modelName=value;
    elseif name=="species"&&parent=="listOfSpecies"&&numel(stack)==3&&stack(2)=="model"
        attrs=nativeSBMLAttributes(tag);
        metadata.speciesIDs(end+1,1)=nativeSBMLAttribute(attrs,'id');
        metadata.speciesCompartments(end+1,1)=nativeSBMLAttribute(attrs,'compartment');
    elseif name=="reaction"&&parent=="listOfReactions"&&numel(stack)==3&&stack(2)=="model"
        attrs=nativeSBMLAttributes(tag);
        metadata.reactions(end+1,1)=template;current=numel(metadata.reactions);
        metadata.reactions(current).id=nativeSBMLAttribute(attrs,'id');
        reactionDepth=depth;side=0;sideDepth=0;annotationDepth=0;
    elseif current>0&&numel(stack)==reactionDepth ...
            &&(name=="listOfReactants"||name=="listOfProducts")
        side=1;if name=="listOfProducts",side=2;end
        sideDepth=depth;
    elseif current>0&&name=="annotation"&&numel(stack)==reactionDepth
        annotationDepth=depth;
    elseif current>0&&side>0&&name=="speciesReference"&&numel(stack)==sideDepth
        attrs=nativeSBMLAttributes(tag);id=nativeSBMLAttribute(attrs,'species');
        raw=nativeSBMLAttribute(attrs,'stoichiometry');coef=1;
        if raw~="",coef=str2double(raw);end
        constant=lower(nativeSBMLAttribute(attrs,'constant'));
        denominator=nativeSBMLAttribute(attrs,'denominator');
        if id==""||~isfinite(coef)||coef<0||ismember(constant,["false","0"]) ...
                ||(denominator~=""&&str2double(denominator)~=1)
            metadata.reactions(current).grossSupported=false;
            metadata.reactions(current).grossStatus="unsupported_or_nonconstant_speciesReference";
        end
        referenceID=nativeSBMLAttribute(attrs,'id');
        if referenceID~=""
            metadata.reactions(current).referenceIDs(end+1,1)=referenceID;
        end
        if side==1
            metadata.reactions(current).reactantIDs(end+1,1)=id;
            metadata.reactions(current).reactantCoefficients(end+1,1)=coef;
        else
            metadata.reactions(current).productIDs(end+1,1)=id;
            metadata.reactions(current).productCoefficients(end+1,1)=coef;
        end
    elseif current>0&&side>0&&name=="stoichiometryMath"
        metadata.reactions(current).grossSupported=false;
        metadata.reactions(current).grossStatus="stoichiometryMath_not_evaluated";
    elseif current>0&&annotationDepth>0&&name=="li"
        attrs=nativeSBMLAttributes(tag);uri=char(nativeSBMLAttribute(attrs,'resource'));
        hit=regexp(uri,'(?:ec-code|ec_code|enzyme-commission)[/:]([1-7]\.[0-9]+\.[0-9]+\.[0-9]+)(?![0-9.\-])','tokens','once');
        if ~isempty(hit),metadata.reactions(current).ec(end+1,1)=string(hit{1});end
        hit=regexp(uri,'bigg\.reaction[/:]([^/?#\s]+)','tokens','once');
        if ~isempty(hit),metadata.reactions(current).bigg(end+1,1)=string(hit{1});end
    elseif name=="initialAssignment"||name=="assignmentRule"||name=="rateRule"
        attrs=nativeSBMLAttributes(tag);symbol=nativeSBMLAttribute(attrs,'symbol');
        if symbol=="",symbol=nativeSBMLAttribute(attrs,'variable');end
        if symbol~="",assignedSymbols(end+1,1)=symbol;end
    end
    if emptyTag
        if current>0&&depth==reactionDepth
            current=0;reactionDepth=0;side=0;sideDepth=0;annotationDepth=0;
        elseif depth==sideDepth
            side=0;sideDepth=0;
        elseif depth==annotationDepth
            annotationDepth=0;
        end
    else
        stack(end+1,1)=name;qualifiedStack(end+1,1)=qualified;
    end
end
assert(isempty(stack),'Anderson:NativeXML','An XML element was not closed.');
for k=1:numel(metadata.reactions)
    metadata.reactions(k).ec=unique(metadata.reactions(k).ec,'stable');
    metadata.reactions(k).bigg=unique(metadata.reactions(k).bigg,'stable');
    if any(ismember(metadata.reactions(k).referenceIDs,assignedSymbols))
        metadata.reactions(k).grossSupported=false;
        metadata.reactions(k).grossStatus="assigned_stoichiometry_not_evaluated";
    end
end
end



function attrs = nativeSBMLAttributes(tag)
% Only quoted XML attribute values are accepted; > inside a quoted value
% does not terminate the tag. Decode entities exactly once.
pattern='(?s)([A-Za-z_][A-Za-z0-9_.:-]*)\s*=\s*(["''])(.*?)\2';
parts=regexp(tag,pattern,'tokens');names=strings(numel(parts),1);values=names;
for k=1:numel(parts)
    p=parts{k};names(k)=string(p{1});raw='';
    if numel(p)>=3,raw=p{3};end
    values(k)=string(nativeXMLDecode(raw));
end
attrs=struct('names',names,'localNames',regexprep(names,'^.*:',''),'values',values);
end



function value = nativeSBMLAttribute(attrs,name)
index=find(attrs.names==string(name),1);
if isempty(index),index=find(attrs.localNames==string(name),1);end
value="";if ~isempty(index),value=attrs.values(index);end
end



function text = nativeXMLDecode(text)
[start,stop,tokens]=regexp(text,'&([^;\s]+);','start','end','tokens');
for k=numel(start):-1:1
    entity=tokens{k}{1};
    switch entity
        case 'amp',value='&';
        case 'lt',value='<';
        case 'gt',value='>';
        case 'quot',value='"';
        case 'apos',value='''';
        otherwise
            code=NaN;
            if startsWith(entity,'#x'),code=hex2dec(entity(3:end));
            elseif startsWith(entity,'#'),code=str2double(entity(2:end));end
            assert(isfinite(code)&&code>=1&&code<=1114111&&code==floor(code) ...
                &&~(code>=55296&&code<=57343),'Anderson:NativeXML', ...
                'Unsupported XML entity: &%s;',entity);
            if code<=65535
                value=char(code);
            else
                code=code-65536;value=char([55296+floor(code/1024),56320+mod(code,1024)]);
            end
    end
    text=[text(1:start(k)-1),value,text(stop(k)+1:end)]; %#ok<AGROW>
end
end



function ix = uniqueIDMatch(id,ids,prefix)
ix=find(ids==id); if numel(ix)==1,return;end
id=regexprep(id,['^' prefix],'');
id=replace(id,["_LSQBKT_","_RSQBKT_","_LPAREN_","_RPAREN_","_DASH_"], ...
    ["[","]","(",")","-"]);
clean=regexprep(ids,['^' prefix],''); ix=find(clean==id);
if numel(ix)==1,return;end
% COBRA converts raw SBML metabolite suffixes _u/_x/_e to [u]/[x]/[e].
% Match that spelling only for metabolites; never merge compartment pools.
if strcmp(prefix,'M_')
    clean=replace(clean,["_LSQBKT_","_RSQBKT_"],["[","]"]);
    clean=regexprep(clean,'\[([A-Za-z_][A-Za-z0-9_]*)\]$','_$1');
    id=regexprep(id,'\[([A-Za-z_][A-Za-z0-9_]*)\]$','_$1');
    ix=find(clean==id);
end
if numel(ix)~=1,ix=[];end
end



function [scale,ok] = primitiveReactionScale(a,b)
% Remove arbitrary whole-column scaling WITHOUT cancelling gross catalysts.
% E.g. 2I+2X->2P is primitive I+X->P, not evidence of an I-pair event.
values=full(nonzeros([a;b]));scale=NaN;ok=false;
if isempty(values)||any(~isfinite(values)|values<=0),return;end
[num,den]=rat(values,1e-9);common=1;
for k=1:numel(den)
    common=lcm(common,den(k));
    if ~isfinite(common)||common>1e6,return;end
end
integers=round(num.*(common./den));divisor=integers(1);
for k=2:numel(integers),divisor=gcd(divisor,integers(k));end
if divisor<=0 || any(abs(integers)>1e12),return;end
scale=common/divisor;
ok=all(abs(values*scale-round(values*scale))<1e-7);
end



function T = cellTable(rows,names,types)
T=table('Size',[size(rows,1) numel(names)],'VariableTypes',types,'VariableNames',names);
if isempty(rows),return;end
for k=1:numel(names)
    if strcmp(types{k},'string')
        T.(names{k})=string(rows(:,k));
    else
        T.(names{k})=vertcat(rows{:,k});
    end
end
end



function s = equation(a,b,model)
s=side(a,model)+" -> "+side(b,model);
end



function s = side(v,model)
ids=find(v>1e-8);pieces=strings(numel(ids),1);
for k=1:numel(ids)
    i=ids(k);
    % Indexing a sparse matrix returns a sparse scalar. sprintf requires a
    % full numeric input. Convert only this scalar, retaining sparse matrices.
    coefficient=full(v(i));
    prefix="";
    if abs(coefficient-1)>1e-8
        prefix=string(sprintf('%.9g ',coefficient));
    end
    pieces(k)=prefix+string(model.mets{i});
end
s=joinText(pieces,' + ');if isempty(ids),s="0";end
end



function s = joinText(values,delimiter)
% Guarantee a scalar empty string for zero-row joins (including empty tables).
values=string(values);values=values(~ismissing(values));
if isempty(values),s="";else,s=join(values(:),delimiter);end
end

% Helpers retained from the supplied A_Master (EC provenance and GPR policy).



function path=findNamed(root,name)
    path=which(name);if ~isempty(path) && isfile(path),return;end
    % A supplied full path (including an off-path temporary test file) is
    % already a file location. Do not prepend pwd or root to it.
    if isfile(name),path=char(name);return;end
    p=fullfile(pwd,name);if isfile(p),path=p;return;end
    p=fullfile(root,name);if isfile(p),path=p;return;end
    path='';
    % MATLAB recursive dir ** supported on modern versions.
    try
        d=dir(fullfile(root,'**',name));
        if ~isempty(d),path=fullfile(d(1).folder,d(1).name);end
    catch
    end
end



function [base,comp]=splitCompartments(mets)
    base=strings(size(mets));comp=strings(size(mets));
    for ii=1:numel(mets)
        x=char(mets(ii));
        t=regexp(x,'^(.*)\[([a-zA-Z])\]$','tokens','once');
        if isempty(t),t=regexp(x,'^(.*)_([ecm])$','tokens','once');end
        if ~isempty(t),base(ii)=string(t{1});comp(ii)=string(t{2});
        else,base(ii)=string(x);comp(ii)="";end
    end
end



function [gpr,glist,status]=decodeGPR(gr,rule,genes)
    gpr="";glist="";status="no_rule";
    gr=strtrim(string(gr));rule=strtrim(string(rule));
    genes=strtrim(string(genes(:)));
    knownGene=~ismissing(genes)&strlength(genes)>0;
    if ~ismissing(gr) && gr~="" && lower(gr)~="nan"
        gpr=gr;status="grRules";
        % grRules may contain gene IDs rather than x(i). Keep original text.
        % Recover gene membership from exact gene tokens where possible.
        present=strings(0,1);
        for j=reshape(find(knownGene),1,[])
            if ~isempty(regexp(char(gr),['(?<![A-Za-z0-9_.-])' regexptranslate('escape',char(genes(j))) '(?![A-Za-z0-9_.-])'],'once'))
                present(end+1,1)=genes(j); %#ok<AGROW>
            end
        end
        glist=joinText(present,';');
    end
    if (gpr=="" || glist=="") && ~ismissing(rule) && rule~="" && lower(rule)~="nan"
        tok=regexp(char(rule),'x\((\d+)\)','tokens');
        if ~isempty(tok)
            idx=unique(cellfun(@(v)str2double(v{1}),tok),'stable');
            if any(idx<1 | idx>numel(genes) | ~isfinite(idx))
                status="invalid_gene_index";return;
            end
            glist=joinText(genes(idx(knownGene(idx))),';');
            gpr=rule;
            [st,en,tokens]=regexp(char(rule),'x\((\d+)\)','start','end','tokens');
            chars=char(rule);
            for q=numel(st):-1:1
                ix=str2double(tokens{q}{1});
                if ~knownGene(ix),continue;end
                chars=[chars(1:st(q)-1) '(' char(genes(ix)) ')' chars(en(q)+1:end)]; %#ok<AGROW>
            end
            gpr=string(chars);status="recovered_rules";
        end
    end
end



function ids=defaultCurrencyIDs()
% Default buffered metabolites. The redox cofactors and CoA are screened
% as potential signals, feeds and seeds under the usual eligibility checks.
    ids=["h","h+","proton","h2o","water","atp","adp","pi","ppi", ...
        "co2","o2","na1","na","k","k1","cl","cl1"];
end



function [codes,fields]=modelECTokens(model,j)
% Union all known EC fields, including a populated fallback after an empty one.
    codes=strings(0,1);fields=strings(0,1);
    names={'rxnECNumbers','rxnEC','eccodes','ecCodes','ecNumbers','rxnECNumber', ...
        'rxnECcodes','rxnEnzymeClassification','circuitSBMLEC'};
    for q=1:numel(names)
        if ~isfield(model,names{q}),continue;end
        value=ecAnnotationAt(model.(names{q}),j,numel(model.rxns));
        found=completeECTokens(value);
        if ~isempty(found)
            codes=[codes;found];fields(end+1,1)="model."+string(names{q}); %#ok<AGROW>
        end
    end
    if isfield(model,'rxnMiriams')
        node=ecAnnotationAt(model.rxnMiriams,j,numel(model.rxns));
        found=namedECAnnotations(node);
        if ~isempty(found)
            codes=[codes;found];fields(end+1,1)="model.rxnMiriams"; %#ok<AGROW>
        end
    end
    codes=unique(codes,'stable');fields=unique(fields,'stable');
end



function value=ecAnnotationAt(values,j,n)
    value=[];
    if iscell(values)
        if numel(values)==n,value=values{j};end
    elseif isstring(values) || isstruct(values)
        if numel(values)==n,value=values(j);end
    elseif ischar(values)
        if n==1,value=values;
        elseif size(values,1)==n,value=values(j,:);end
    end
end



function codes=completeECTokens(value)
% Only full four-field ECs qualify. Partial, blank and non-EC labels do not.
    codes=strings(0,1);
    if iscell(value)
        for k=1:numel(value),codes=[codes;completeECTokens(value{k})];end %#ok<AGROW>
    elseif isstruct(value)
        fields=fieldnames(value);
        for k=1:numel(value)
            for q=1:numel(fields)
                codes=[codes;completeECTokens(value(k).(fields{q}))]; %#ok<AGROW>
            end
        end
    elseif ischar(value) || isstring(value)
        text=string(value);text=text(~ismissing(text));
        if isempty(text),return;end
        text=char(join(text(:),' '));
        hit=regexp(text,'(?<![0-9.])[1-7]\.[0-9]+\.[0-9]+\.[0-9]+(?![0-9.\-])','match');
        codes=string(hit(:));
    end
    codes=unique(codes,'stable');
end



function codes=namedECAnnotations(node)
% Parse only EC-labelled namespaces, keys, or explicit EC-code URIs.
% A bare number elsewhere in a database payload is NOT an EC annotation.
    codes=strings(0,1);
    if iscell(node)
        for k=1:numel(node),codes=[codes;namedECAnnotations(node{k})];end %#ok<AGROW>
    elseif isstruct(node)
        names=fieldnames(node);
        for k=1:numel(node)
            % COBRA MIRIAM: name='ec-code', ids={'1.2.3.4'}.
            for nsName={'name','namespace','database','data_source'}
                if isfield(node,nsName{1})
                    ns=node(k).(nsName{1});
                    if (ischar(ns) || isstring(ns)) && isECNamespace(ns)
                        for idName={'ids','id','identifier','identifiers','accession','value'}
                            if isfield(node,idName{1})
                                codes=[codes;completeECTokens(node(k).(idName{1}))]; %#ok<AGROW>
                            end
                        end
                    end
                end
            end
            for q=1:numel(names)
                val=node(k).(names{q});
                if isECNamespace(names{q})
                    codes=[codes;completeECTokens(val)]; %#ok<AGROW>
                else
                    codes=[codes;namedECAnnotations(val)]; %#ok<AGROW>
                end
            end
        end
    elseif ischar(node) || isstring(node)
        vals=string(node);vals=vals(~ismissing(vals));
        for k=1:numel(vals)
            text=char(vals(k));
            if ~isempty(regexpi(text,'(ec-code|ec_code|enzyme-commission|(^|\s)EC:)[/: ]','once'))
                codes=[codes;completeECTokens(text)]; %#ok<AGROW>
            end
        end
    end
    codes=unique(codes,'stable');
end



function tf=isECNamespace(value)
    text=lower(string(value));text=regexprep(text,'[^a-z0-9]','');
    tf=isscalar(text) && any(text==["ec","eccode","eccodes","ecnumber","ecnumbers", ...
        "enzymecommission","enzymecommissionnumber","enzymeclassification", ...
        "ecx0x2dcode","ec0x2dcode"]);
end





function [assignment,ok] = distinctBranchECs(sets,requireDistinct)
assignment=strings(1,numel(sets));ok=all(~cellfun(@isempty,sets));if ~ok,return;end
if ~requireDistinct
    for k=1:numel(sets),assignment(k)=sets{k}(1);end
    return;
end
[~,order]=sort(cellfun(@numel,sets));
[assignment,ok]=assignBranchECRecursive(sets,order,1,assignment,strings(0,1));
end




function [assignment,ok] = assignBranchECRecursive(sets,order,k,assignment,used)
if k>numel(order),ok=true;return;end
index=order(k);ok=false;
for code=reshape(sets{index},1,[])
    if any(used==code),continue;end
    trial=assignment;trial(index)=code;
    [trial,valid]=assignBranchECRecursive(sets,order,k+1,trial,[used;code]);
    if valid,assignment=trial;ok=true;return;end
end
end




function [T,capped]=joinInterfaces(designs,branches,N,output,links,ctx,cfg)
% Input connectors are already part of each branch pair. Output links
% already pass the counter/neuron isolation checks.
rows=cell(0,5);capped=false;tests=0;
for d=1:height(designs)
    br=branches(designs.BranchPairID(d));n=designs.NeuronID(d);
    out=links.OutputRouteID(links.NeuronID==N.NeuronID(n));
    for j=reshape(out,1,[])
        if tests>=cfg.maxInterfaceJoinTests||size(rows,1)>=cfg.maxDesigns
            capped=true;break;
        end
        tests=tests+1;b=output(j);
        if any(ismember(ctx.rx(b.path),br.rx))||~isempty(intersect(b.parts,br.parts)),continue;end
        rows(end+1,:)={size(rows,1)+1,designs.DesignID(d),br.campRoute,br.dagRoute,j}; %#ok<AGROW>
    end
    if capped,break;end
end
T=cellTable(rows,{'CompleteID','Stage7DesignID','CAMPRouteID','DAGRouteID','OutputRouteID'}, ...
    {'double','double','double','double','double'});
end



function [trace,signals,roles]=labelConversions(trace,input,prefixM,prefixR)
% Preserve endpoint/sink roles and number only the extra internal steps.
n=numel(trace)-1;
if prefixM=="m_N"
    signals=[input "m_Nf_1" numberedLabels("m_Nmid_1_",n-2) "m_Nd_1"];
    roles=["r_Nf_1" numberedLabels("r_Nmid_1_",n-2) "r_Nd_1" "r_Nr_1"];
elseif n==1
    signals=[input prefixM+"d"];
    roles=[prefixR+"d" prefixR+"r"];
else
    signals=[input prefixM+"f" numberedLabels(prefixM+"mid_",n-2) prefixM+"d"];
    roles=[prefixR+"f" numberedLabels(prefixR+"mid_",n-2) prefixR+"d" prefixR+"r"];
end
end




function labels=numberedLabels(prefix,n)
labels=strings(1,n);
for k=1:n,labels(k)=prefix+sprintf('%02d',k);end
end




function printInterfaceBlock(fid,path,prefix,ctx,r,padded)
if isempty(path.path)
    report(fid,'  The messenger is already the required input metabolite.');
    return;
end
report(fid,['  Connector trace: ' char(joinText(ctx.ids(path.trace),' -> '))]);
report(fid,['  Module net equation: ' char(step2NamedSide(max(-path.net,0),r)+" -> "+step2NamedSide(max(path.net,0),r))]);
for j=1:numel(path.path)
    number=string(j);if padded,number=compose('%02d',j);end
    role=prefix+"_"+number;
    report(fid,sprintf('  %s module flux multiplier: %.9g',role,path.flux(j)));
    printReportPath(fid,path.path(j),role,ctx,r);
end
end




function printReportPath(fid,path,roles,ctx,r)
assert(numel(path)==numel(roles),'Anderson:Report','A reaction label count does not match the path.');
for j=1:numel(path)
    o=path(j);
    step2PrintReaction(fid,roles(j),ctx.rx(o),ctx.direction(o),r);
end
end




function [ec,source,reference]=reportEC(j,ctx)
model=ctx.model;
if endsWith(string(model.rxns{j}),"__mem")
    ec="";source="Puniya membrane stoichiometry";reference="model reaction "+model.nativeID(j);
    return;
end
if model.nativeID(j)=="BBOX1_CURATED"
    ec="1.14.11.1";source="Curated BBOX1 reaction";
    reference="https://iubmb.qmul.ac.uk/enzyme/EC1/14/11/1.html";
    return;
end
ec=joinText(ctx.codes{j},'; ');source="";reference="";
if ec~="",source="Puniya SBML and COBRA annotation";end
if ec~=""
    reference="model reaction "+model.nativeID(j);
    return;
end
% Resolve the two output enzymes against exact native identities and the
% projected net reaction, including substrates and stoichiometry.
n=ctx.P(:,j)-ctx.R(:,j);
switch model.nativeID(j)
    case "GLUCYS"
        compounds=["atp[in]","cys_L[in]","glu_L[in]","adp[in]","glucys[in]","h[in]","pi[in]"];
        candidate="6.3.2.2";url="https://iubmb.qmul.ac.uk/enzyme/EC6/3/2/2.html";
    case "GTHS"
        compounds=["atp[in]","glucys[in]","gly[in]","adp[in]","gthrd[in]","h[in]","pi[in]"];
        candidate="6.3.2.3";url="https://iubmb.qmul.ac.uk/enzyme/EC6/3/2/3.html";
    otherwise
        return;
end
[ok,ix]=ismember(compounds,string(model.mets));
if all(ok)&&nnz(abs(n)>1e-8)==7&&all(abs(full(n(ix(:)))-[-1;-1;-1;1;1;1;1])<1e-8)
    ec=candidate;source="IUBMB reaction matched to model stoichiometry";reference=url;
end
end




function G=buildInterfaceGraph(ctx,domain)
rows=cell(numel(ctx.rx),1);
if nargin<2,domain=true(size(ctx.known));end
for o=reshape(find(ctx.known&domain),1,[])
    net=ctx.B(:,o)-ctx.A(:,o);
    from=find(net<-1e-8&~ctx.currency);to=find(net>1e-8&~ctx.currency);
    [u,v]=ndgrid(from,to);
    rows{o}=[u(:) v(:) repmat(o,numel(u),1)];
end
edges=vertcat(rows{:});
G=struct('edges',edges,'from',{cell(numel(ctx.ids),1)},'to',{cell(numel(ctx.ids),1)});
for k=1:size(edges,1)
    u=edges(k,1);v=edges(k,2);
    G.from{u}(end+1)=k;G.to{v}(end+1)=k;
end
end




function [routes,links,audit]=searchArmConnectors(source,otherSignals,rails,mem,motif,G,ctx,cfg,inside)
routes=emptyInterfaceRoutes();linkRows=cell(0,8);auditRows=cell(0,12);
cache=containers.Map('KeyType','char','ValueType','any');
routeID=containers.Map('KeyType','char','ValueType','double');
domain=false(numel(ctx.rx),1);domain(G.edges(:,3))=true;
if isempty(rails)
    auditRows(1,:)={0,ctx.ids(source),"","","",0,Inf,0,0,0,false,"no_eligible_arm"};
end
for k=1:numel(rails)
    r=rails(k);armRx=ctx.rx(r.path(:));
    if inside
        ports=reshape(find([mem.inner]==r.input),1,[]);
        keep=false(size(ports));
        for j=1:numel(ports)
            t=mem(ports(j));
            keep(j)=~ismember(t.rx,[motif.rx;armRx]) ...
                &&isempty(intersect(t.parts,union(motif.parts,otherSignals))) ...
                &&isempty(setdiff(intersect(t.parts,r.parts),r.input));
        end
        ports=ports(keep);
    else
        ports=0;
    end
    if isempty(ports)
        auditRows(end+1,:)={r.id,ctx.ids(source),ctx.ids(r.input),"","",0,Inf,0,0,0,false,"no_isolated_input_membrane"}; %#ok<AGROW>
    end
    for port=ports
        target=r.input;parts=r.parts;used=armRx;memID="";memDirection=0;
        if port~=0
            t=mem(port);target=t.outer;parts=union(parts,t.parts);
            used=[used;t.rx];memID=ctx.model.nativeID(t.rx);memDirection=t.direction;
        end
        % The only allowed shared signal is the output port of this connector.
        % For F it is the cytosolic cargo. The membrane supplies its enclosed copy.
        blocked=union(otherSignals,setdiff(parts,target));
        allowed=domain&interfaceMask(source,target,[],ctx,motif) ...
            &~ismember(ctx.rx,used)&~full(any(ctx.A(blocked,:)+ctx.B(blocked,:)>1e-8,1))';
        sc=struct('distance',Inf,'tests',0,'unresolved',0,'capped',false);
        if ismember(source,motif.parts)||ismember(source,blocked)||ismember(target,otherSignals)
            found=emptyInterfaceRoutes();status="input_overlaps_existing_signal";
        elseif source==target
            found=struct('start',source,'target',target,'path',[],'trace',source,'parts',source, ...
                'flux',zeros(0,1),'net',sparse(numel(ctx.ids),1),'overlap',[]);
            status="direct_input";sc.distance=0;
        else
            key=sprintf('%d,',[target;find(allowed)]);
            if isKey(cache,key)
                saved=cache(key);found=saved{1};sc=saved{2};
            else
                [found,sc]=findInputRoutesByDepth(source,target,allowed,ctx,motif,G,cfg);
                cache(key)={found,sc};
            end
            status="routes_retained";
            if isempty(found)
                if ~isfinite(sc.distance),status="no_graph_path";
                elseif sc.distance>cfg.maxSteps,status="beyond_connector_depth";
                elseif sc.capped,status="search_capped";
                elseif sc.unresolved>0,status="solver_unresolved";
                else,status="no_balanced_route";
                end
            end
        end
        for a=reshape(found,1,[])
            key=sprintf('%d,',[a.target sort(a.path)]);
            if ~isKey(routeID,key)
                routes(end+1)=a;routeID(key)=numel(routes); %#ok<AGROW>
            end
            linkRows(end+1,:)={r.id,routeID(key),port,ctx.ids(a.target),ctx.ids(r.input), ...
                numel(a.path),memID,memDirection}; %#ok<AGROW>
        end
        auditRows(end+1,:)={r.id,ctx.ids(source),ctx.ids(r.input),ctx.ids(target),memID,memDirection, ...
            sc.distance,sc.tests,sc.unresolved,numel(found),sc.capped,status}; %#ok<AGROW>
    end
end
links=cellTable(linkRows,{'RailID','RouteID','MembraneIndex','CytosolicTarget','ArmInput', ...
    'ConnectorSteps','MembraneReactionID','MembraneDirection'}, ...
    {'double','double','double','string','string','double','string','double'});
links=sortrows(links,{'ConnectorSteps','RailID','RouteID','MembraneIndex'});
audit=cellTable(auditRows,{'RailID','SourceID','ArmInput','CytosolicTarget','MembraneReactionID', ...
    'MembraneDirection','GraphDistance','BalanceTests','SolverUnresolved','RoutesRetained', ...
    'SearchCapReached','Status'}, ...
    {'double','string','string','string','string','double','double','double','double','double','logical','string'});
end

function [routes,sc]=findInputRoutesByDepth(source,target,allowed,ctx,motif,G,cfg)
routes=emptyInterfaceRoutes();
distance=reverseDistances(target,allowed,G);
sc=struct('distance',distance(source),'tests',0,'unresolved',0,'capped',false);
if sc.distance>cfg.maxSteps,return;end
% Give short routes their own budget before the larger search frontier
% at depth seven or eight can consume it.
first=max(1,sc.distance);
for d=first:cfg.maxSteps
    runCfg=cfg;runCfg.maxSteps=d;
    runCfg.maxRoutesPerEndpoint=cfg.maxRoutesPerEndpoint-numel(routes);
    if runCfg.maxRoutesPerEndpoint==0,sc.capped=true;return;end
    [found,coverage]=findInterfaceRoutes(source,target,allowed,ctx,motif,G,runCfg,d);
    routes=[routes found]; %#ok<AGROW>
    sc.tests=sc.tests+coverage.tests;
    sc.unresolved=sc.unresolved+coverage.unresolved;
    sc.capped=sc.capped||coverage.capped;
end
end

function [routes,coverage]=searchGlutathioneOutputs(gsh,gssg,neurons,ctx,motif,G,cfg)
[ok,starts]=ismember(unique(string(neurons.NeuronOutputID),'stable'),ctx.ids);
assert(all(ok),'Anderson:Checkpoint','A saved m_Nd pool is missing from the model.');
terminal=ctx.names(ctx.rx)=="GTHS"&ctx.direction==1&full(ctx.B(gsh,:)>1e-8)';
assert(any(terminal&ctx.known),'Anderson:Glutathione','Expected gross GTHS production is missing.');
% Permit GTHS as the only producer and prohibit any GSH/GSSG consumption.
gshPolicy=(full(ctx.B(gsh,:)<=1e-8)'|terminal) ...
    & full(all(ctx.A([gsh gssg],:)<=1e-8,1))' & full(ctx.B(gssg,:)<=1e-8)';
routes=emptyInterfaceRoutes();audit=cell(numel(starts),10);
for k=1:numel(starts)
    start=starts(k);
    if k==1||mod(k,8)==0||k==numel(starts)
        fprintf('Output block | source %d/%d | %s.\n',k,numel(starts),ctx.ids(start));
    end
    allowed=gshPolicy&interfaceMask(start,gsh,[],ctx,motif);
    [paths,sc]=findInterfaceRoutes(start,gsh,allowed,ctx,motif,G,cfg);
    routes=[routes paths]; %#ok<AGROW>
    audit(k,:)={ctx.ids(start),ctx.ids(gsh),"saved_neuron_m_Nd",sc.distance,sc.distance, ...
        numel(paths),numel(paths),sc.tests,sc.unresolved,sc.capped};
end
coverage=interfaceCoverage(audit);
end




function allowed=interfaceMask(start,target,diagnosticShared,ctx,motif)
blocked=setdiff(motif.parts,diagnosticShared);
allowed=ctx.known(:)&~ismember(ctx.rx,motif.rx) ...
    & ~full(any(ctx.A(blocked,:)+ctx.B(blocked,:)>1e-8,1))' ...
    & full(ctx.A(target,:)<=1e-8)' & full(ctx.B(start,:)<=1e-8)';
end




function [routes,sc]=findInterfaceRoutes(start,target,allowed,ctx,motif,G,cfg,minSteps)
% Shortest-first simple connector paths. Positive multipliers are checked
% on full stoichiometry before any path counts as a route.
if nargin<8,minSteps=1;end
routes=emptyInterfaceRoutes();
distance=reverseDistances(target,allowed,G);
sc=struct('distance',distance(start),'tests',0,'unresolved',0,'capped',false);
if start==target||distance(start)>cfg.maxSteps,return;end
queue=struct('path',[],'trace',start);head=1;expansions=0;
seen=containers.Map('KeyType','char','ValueType','logical');
% Exact-depth extension passes use a stack to reach completed paths even
% when a broad intermediate frontier would exhaust the expansion budget.
exactDepth=minSteps>1;
while head<=numel(queue)
    if exactDepth
        state=queue(end);queue(end)=[];
    else
        state=queue(head);head=head+1;
    end
    node=state.trace(end);depth=numel(state.path);
    for k=reshape(G.from{node},1,[])
        v=G.edges(k,2);o=G.edges(k,3);
        if ~allowed(o)||depth+1+distance(v)>cfg.maxSteps ...
                ||ismember(v,state.trace)||ismember(ctx.rx(o),ctx.rx(state.path)),continue;end
        if v==target&&depth+1<minSteps,continue;end
        if expansions>=cfg.maxExpansions,sc.capped=true;return;end
        expansions=expansions+1;
        path=[state.path o];trace=[state.trace v];
        if v==target
            key=sprintf('%d,',sort(path));
            if isKey(seen,key),continue;end
            seen(key)=true;sc.tests=sc.tests+1;
            [flux,net,solved]=balanceInterface(start,target,path,ctx);
            if ~solved,sc.unresolved=sc.unresolved+1;end
            if isempty(flux),continue;end
            if numel(routes)>=cfg.maxRoutesPerEndpoint,sc.capped=true;return;end
            parts=unique(vertcat(ctx.parts{path}));
            routes(end+1)=struct('start',start,'target',target,'path',path, ...
                'trace',trace,'parts',parts,'flux',flux,'net',net, ...
                'overlap',intersect(parts,motif.parts)); %#ok<AGROW>
        elseif numel(queue)<cfg.maxStates
            queue(end+1)=struct('path',path,'trace',trace); %#ok<AGROW>
        else
            sc.capped=true;
        end
    end
end
end




function distance=reverseDistances(target,allowed,G)
distance=inf(numel(G.to),1);
distance(target)=0;queue=target;head=1;
while head<=numel(queue)
    v=queue(head);head=head+1;
    for k=reshape(G.to{v},1,[])
        u=G.edges(k,1);o=G.edges(k,3);
        if allowed(o)&&isinf(distance(u))
            distance(u)=distance(v)+1;
            queue(end+1)=u; %#ok<AGROW>
        end
    end
end
end




function [flux,net,solved]=balanceInterface(start,target,path,ctx)
a=ctx.A(:,path);b=ctx.B(:,path);N=b-a;
internal=find(~ctx.currency&any(a>1e-8,2)&any(b>1e-8,2));
internal=setdiff(internal,[start target]);
A=full([N(internal,:);N(start,:)]);
[flux,solved]=positiveFlux(A,[zeros(numel(internal),1);-1]);
net=[];
if isempty(flux),return;end
net=N*flux;
if net(target)<=1e-8,flux=[];return;end
feed=setdiff(find(net<-1e-8&~ctx.currency),start);
available=ctx.currency;available(feed)=true;
without=substrateClosure(available,a,b);
available(start)=true;
[with,fired]=substrateClosure(available,a,b);
if without(target)||~with(target)||~all(fired),flux=[];end
end




function r=emptyInterfaceRoutes()
r=struct('start',{},'target',{},'path',{},'trace',{},'parts',{},'flux',{},'net',{},'overlap',{});
end




function T=describeRoutes(routes,ctx,role)
rows=cell(numel(routes),13);
for k=1:numel(routes)
    a=routes(k);
    cof=setdiff(find(a.net<-1e-8),a.start);
    rows(k,:)={k,role,ctx.ids(a.start),ctx.ids(a.target),numel(a.path), ...
        joinText(ctx.ids(a.trace),' -> '),rxText(a.path,ctx),dirText(a.path,ctx), ...
        joinText(compose('%.9g',a.flux),';'),equation(max(-a.net,0),max(a.net,0),ctx.model), ...
        joinText(ctx.ids(cof),';'),joinText(ctx.ids(a.overlap),';'),isempty(a.overlap)};
end
T=cellTable(rows,{'RouteID','Block','FromID','ToID','ReactionCount','ConnectorTrace', ...
    'ReactionIDs','Directions','FluxMultipliers','NetEquation','AdditionalFeeds', ...
    'SharedWithAnderson','AndersonIsolationPassed'}, ...
    {'double','string','string','string','double','string','string','string','string','string','string','string','logical'});
end




function T=interfaceCoverage(rows)
T=cellTable(rows,{'FromID','ToID','TargetScope','StrictGraphDistance', ...
    'SearchedGraphDistance','RoutesRetained','ScaffoldIsolatedRoutes','BalanceTests', ...
    'SolverUnresolved','SearchCapReached'}, ...
    {'string','string','string','double','double','double','double','double','double','logical'});
end




function T=linkNeuronOutputs(routes,neurons,counters,C,N,ctx)
rows=cell(0,6);
[ok,ports]=ismember(string(N.NeuronOutputID),ctx.ids);
assert(all(ok),'Anderson:Checkpoint','Missing saved neuron ports.');
for k=1:numel(routes)
    a=routes(k);rx=ctx.rx(a.path);
    for j=reshape(find(ports==a.start),1,[])
        neuron=neurons(j);counter=counters(neuron.counter);
        if any(ismember(rx,ctx.rx([neuron.path counter.path]))) ...
                ||~isempty(setdiff(intersect(a.parts,union(neuron.parts,counter.parts)),a.start)),continue;end
        rows(end+1,:)={k,N.NeuronID(j),C.CounterID(neuron.counter),ctx.ids(a.start), ...
            ctx.ids(a.target),numel(a.path)}; %#ok<AGROW>
    end
end
T=cellTable(rows,{'OutputRouteID','NeuronID','CounterID','m_Nd','GlutathioneID','OutputReactionCount'}, ...
    {'double','double','double','string','string','double'});
end




function [v,solved] = positiveFlux(A,b)
% Solve the caller's exact positive-flux accounting constraints A*v=b.
% Production fixes gross I consumption and production. For a feed adapter
% the constraints normalize precursor uptake and balance intermediates.
% Use the unique linear solution where possible, else LP. Flux multipliers
% are stoichiometric weights, NOT physiological rates or fitted constants.
tol=1e-8; n=size(A,2); v=[];solved=true;
if rank(A)==n
    candidate=A\b;
    if all(candidate>1e-9) && norm(A*candidate-b,Inf)<tol,v=candidate;end
    return;
end
if rank([A b])>rank(A),return;end
try
    if exist('linprog','file')~=0
        options=optimoptions('linprog','Display','none');
        [candidate,~,flag]=linprog(ones(n,1),[],[],A,b,ones(n,1)*1e-7,[],options);
        if flag==-2,return;end
        if flag<=0,solved=false;return;end
    elseif exist('solveCobraLP','file')~=0
        problem=struct('A',sparse(A),'b',b,'c',ones(n,1),'lb',ones(n,1)*1e-7, ...
            'ub',inf(n,1),'csense',repmat('E',size(A,1),1),'osense',1);
        answer=solveCobraLP(problem);
        if answer.stat==0,return;end
        if answer.stat~=1,solved=false;return;end
        candidate=answer.full;
    else
        solved=false;return;
    end
    if numel(candidate)==n && all(candidate>1e-9) && norm(A*candidate-b,Inf)<tol
        v=candidate;
    else
        solved=false;
    end
catch
    solved=false;
end
end




function [available,fired] = substrateClosure(available,a,b)
fired=false(size(a,2),1);changed=true;
while changed
    changed=false;
    for j=1:size(a,2)
        if ~fired(j) && all(available(a(:,j)>1e-12))
            fired(j)=true;available(b(:,j)>1e-12)=true;changed=true;
        end
    end
end
end




function step2PrintReaction(fid,role,j,direction,ctx)
model=ctx.model;a=ctx.R(:,j);b=ctx.P(:,j);if direction<0,tmp=a;a=b;b=tmp;end
report(fid,char(role));report(fid,['  ID: ' char(model.nativeID(j))]);report(fid,['  Name: ' model.rxnNames{j}]);
if isfield(model,'circuitMergedRxnIDs')&&numel(model.circuitMergedRxnIDs)==numel(model.rxns) ...
        &&contains(model.circuitMergedRxnIDs(j),";")
    report(fid,['  Cell-free merged copies: ' char(model.circuitMergedRxnIDs(j))]);
end
report(fid,sprintf('  Direction: %+d relative to model.S',direction));
[ec,source,reference]=reportEC(j,ctx);if ec=="",ec="UNRESOLVED (no annotation inferred)";end
report(fid,['  Resolved EC: ' char(ec)]);
report(fid,['  EC annotation source: ' char(source)]);report(fid,['  EC annotation reference: ' char(reference)]);
report(fid,['  Equation: ' char(step2NamedSide(a,ctx)+" -> "+step2NamedSide(b,ctx))]);
[gpr,genes,~]=decodeGPR(string(model.grRules{j}),string(model.rules{j}),string(model.genes));
% Optional annotations can be missing even for an accepted reaction.
report(fid,"  GPR: "+joinText(gpr,';'));
report(fid,"  Resolved genes: "+joinText(genes,';'));
report(fid,'');
end




function s = step2NamedSide(v,ctx)
model=ctx.model;
idx=find(v>1e-8);pieces=strings(numel(idx),1);
for k=1:numel(idx)
    i=idx(k);name=step2MetName(model,i);coefficient=full(v(i));prefix="";
    if abs(coefficient-1)>1e-8,prefix=string(sprintf('%.12g ',coefficient));end
    if isfield(ctx,'signalIndices')&&isfield(ctx,'signalLabels')
        labels=string(ctx.signalLabels(ctx.signalIndices==i));
        labels=unique(labels(labels~=""),'stable');
        if ~isempty(labels),name=name+" ("+joinText(labels,' / ')+")";end
    end
    pieces(k)=prefix+name+" ["+string(model.mets{i})+"]";
end
s=joinText(pieces,' + ');if isempty(idx),s="0";end
end




function name = step2MetName(model,i)
name=string(model.mets{i});
if isfield(model,'metNames')&&numel(model.metNames)==numel(model.mets)
    candidate=string(model.metNames(i));if ~ismissing(candidate)&&candidate~="",name=candidate;end
end
end




function step2Signal(fid,role,i,model)
report(fid,sprintf('  %-9s: %s | %s',role,string(model.mets{i}),step2MetName(model,i)));
end




function step2Section(fid,title)
report(fid,sprintf('\n============================================================\n%s\n============================================================',title));
end




function report(fid,msg)
    fprintf(fid,'%s\n',char(msg));
end



