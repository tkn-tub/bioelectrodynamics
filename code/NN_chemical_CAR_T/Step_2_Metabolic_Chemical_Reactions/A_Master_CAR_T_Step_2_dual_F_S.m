function results = A_Master_CAR_T_Step_2_dual_F_S()
% Search for an inner-compartment Anderson circuit. Only Block 0 can use
% reverse cytosolic enzyme reactions with a negative Puniya lower bound.
% Other enzyme roles use +1 relative to the model's stoichiometry.
% Membrane carriers keep either direction when Puniya bounds allow it.
% Run with Puniya2021_TNM1055.xml and COBRA on the MATLAB path.
% Optionally reuses a full forward CoA module catalog beside the script or
% in a previous output directory. Its stoichiometry is revalidated against
% this model. Membrane interfaces and all downstream results are rebuilt.
% Results are written to CAR_T_DAG_Membrane_Output under the current folder.
% Block 0S and Block 0F share one cytosolic DAG input pool.
% The computational compartment uses the native c/m enzyme projection.
%
% Search stages
% 1. Find a forward CoA core with independent one- and two-copy losses.
% 2. Find separate antiports for production and linear loss. On both sides
%    the chosen signal exits unchanged and a different cargo enters.
%    Test direct feed matches and short forward cargo-to-feed adapters.
%    Keep isolated interface pairs even if no messenger-linked arm is found.
% 3. Search AMP-free enclosed S/F arms, and find two routes from the same
%    cytosolic DAG to separate inlet carriers. Only the DAG pool may be
%    shared between the arms. Also test direct inlets for the selected
%    S/F signals. An S inlet can feed the signal directly while an isolated
%    forward enzyme drains one copy of it. Test all audited sink candidates
%    and keep the inlet by itself as a fallback. These options have no
%    separate enzyme delay arm. Block 0S may involve AMP; Block 0F is AMP-free.
% 4. Reserve HMR_0912 as r_Nf (sphingosine to UDP). Require a distinct
%    forward r_cr that consumes the same sphingosine pool. The curated
%    human SPHK1 reaction is available only for r_cr.
% 5. Search for a neuron ending at dUDP with an independent removal reaction.
%    Follow a separate connector from dUDP to an enclosed export cargo and
%    then to cytosolic GSH synthesis. The export can carry another signal.
%    Check reaction reuse, metabolite overlap and positive flux balance.
%    Recycled intermediates may need an initial seed. Keep the previous
%    enclosed-output search as a diagnostic fallback.
% A failed stage remains visible in the TXT and coverage CSVs.

cfg=struct('maxParticipants',16,'maxCoreDepth',6,'maxCoreStates',30000, ...
    'maxCoreClosures',95000,'maxModules',800,'maxMembraneTests',200000, ...
    'maxAntiportPairs',30000,'maxDownstreamInterfaces',8, ...
    'maxGateAdapterSteps',2,'maxGateRoutesPerEndpoint',12,'slowBranchReactions',3,'fastBranchReactions',3, ...
    'maxBranchTestsPerDepth',200000,'maxBranchStatesPerDepth',20000, ...
    'maxBranchRailsPerDepth',6000,'maxBranchPairTests',200000,'maxBranchPairs',600, ...
    'maxDesignTests',120000,'maxDesigns',1000, ...
    'maxCounterLeakTests',20000,'maxCounters',70, ...
    'counterOutputPoolID',"sphings[in]",'neuronEntryReactionID',"HMR_0912", ...
    'neuronEntryProductPoolID',"udp[in]",'includeCuratedSPHK1Drain',true, ...
    'neuronOutputPoolID',"dudp[in]", ...
    'neuronMinDepth',2,'neuronMaxDepth',6,'maxNeuronPathStates',1000, ...
    'maxNeuronsPerCounter',12,'maxSteps',6,'maxFastConnectorSteps',8, ...
    'maxReceiverSteps',3,'maxReceiverRoutesPerExport',4,'maxOutputPlans',200, ...
    'maxTransportNeuronStates',8000,'neuronBufferedPoolIDs',["nadp[in]","nadph[in]"], ...
    'maxStates',8000,'maxExpansions',16000, ...
    'maxRoutesPerEndpoint',16,'maxInterfaceJoinTests',200000);
outputDir=fullfile(pwd,'CAR_T_DAG_Membrane_Output');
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
[ctx,mem,inputCtx,exports]=prepareForwardModel(model,base,comp,R,P,known,sbmlEC,cfg);
I=poolIndex(ctx.ids,"coa[in]");
[modules,mt,searchAudit]=loadForwardCatalog(ctx,I);
if isempty(modules)
    [modules,mt,searchAudit]=findForwardModules(I,ctx,mem,cfg);
end
writetable(mt,fullfile(outputDir,'01_Forward_Anderson_Modules.csv'));
writetable(searchAudit,fullfile(outputDir,'01_Forward_Core_Coverage.csv'));
fprintf('Forward-only enzyme search | %d CoA modules in catalog.\n',height(mt));
G=buildInterfaceGraph(ctx);
[interfaces,it,gateCoverage,pairCap]=findAntiportInterfaces(modules,mem,I,ctx,G,cfg);
writetable(it,fullfile(outputDir,'02_Antiport_Connections.csv'));
writetable(gateCoverage,fullfile(outputDir,'02_Antiport_Coverage.csv'));
screenLimit=pairCap||any(gateCoverage.AdapterSearchCapReached);
fprintf('Antiport search | %d compatible interface pairs retained.\n',numel(interfaces));
% Preserve all structural pairs in the CSV. Prefer pairs that can proceed
% to the delay-arm search when allocating the separate downstream budget.
hasSInlet=it.SDirectSignalInlets~="";
goodS=it.SForwardBranchTerminals;
goodF=it.FForwardBranchTerminals;
[~,order]=sortrows([-double(goodS&goodF),-double(hasSInlet&goodF), ...
    -double(goodS|goodF),it.SAdapterSteps+it.FAdapterSteps,it.InterfaceID]);
interfaceIDs=order(1:min(numel(order),cfg.maxDownstreamInterfaces));
outside=endsWith(inputCtx.names(inputCtx.rx),"__cyt")|inputCtx.names(inputCtx.rx)=="BBOX1_CURATED";
G0=buildInterfaceGraph(inputCtx,outside);
fprintf('Block 0 | %d cytosolic reverse orientations available.\n',nnz(inputCtx.direction==-1));
local=cell(numel(interfaceIDs),1);
summaryRows=cell(numel(interfaceIDs),23);
for k=1:numel(interfaceIDs)
    dirName=sprintf('Interface_%02d',interfaceIDs(k));
    folder=fullfile(outputDir,dirName);if ~isfolder(folder),mkdir(folder);end
    spec=interfaces(interfaceIDs(k));
    fprintf('Interface %d/%d | antiport pair %d | S=%s F=%s.\n',k,numel(interfaceIDs), ...
        interfaceIDs(k),ctx.ids(spec.S),ctx.ids(spec.F));
    m=modules(spec.module);
    local{k}=runForwardInterface(folder,ctx,G,inputCtx,G0,m,spec,mem,I,cfg,exports);
    a=local{k};
    summaryRows(k,:)={interfaceIDs(k),spec.module,a.branchPairs,a.counterCount,a.neuronCount, ...
        a.completeCount,a.stageLimit,string(dirName),a.independentNeurons,a.sharedNeurons,a.neuronLimit, ...
        a.dagRoutesS,a.dagRoutesF,a.sRails,a.fRails,a.dagArmsS,a.dagArmsF, ...
        a.sDirectLinks,a.fDirectLinks,a.delayPairs,a.connectedCount,a.sSinkPairs,a.membraneCount};
end
summary=cellTable(summaryRows,{'InterfaceID','ModuleID','MatchedBranchPairs','ForwardCounters', ...
    'ForwardNeurons','CompleteDesigns','StageLimitReached','ReportFolder', ...
    'IndependentDrainNeurons','NeuronEntryDrainNeurons','NeuronStageLimitReached', ...
    'DAGRoutesToS','DAGRoutesToF','AMPFreeSRails','AMPFreeFRails','SRailsWithDAG','FRailsWithDAG', ...
    'DAGToSDirectInletLinks','DAGToFDirectInletLinks','PairsWithBothDelayArms', ...
    'DAGToGlutathioneConnections','PairsWithSSink','MembraneGSHConnections'}, ...
    {'double','double','double','double','double','double','logical','string','double','double','logical', ...
    'double','double','double','double','double','double','double','double','double','double','double','double'});
writetable(summary,fullfile(outputDir,'10_Forward_Interface_Summary.csv'));
reportFile=fullfile(outputDir,'Step_2_Results.txt');
writeForwardSummary(reportFile,ctx,modules,height(mt),summary,local,outputDir,searchAudit,screenLimit,I,cfg,it);
fprintf('Common-DAG search results | %s.\n',reportFile);
results=struct('modules',mt,'coreCoverage',searchAudit,'antiportInterfaces',it,'antiportCoverage',gateCoverage, ...
    'interfaceSummary',summary,'membraneScreenLimitReached',screenLimit,'reportFile',reportFile);
end

function [modules,T,audit]=loadForwardCatalog(ctx,I)
modules=[];T=table();audit=table();
here=string(fileparts(mfilename('fullpath')));
roots=unique([string(pwd) here],'stable');
previous=["","CAR_T_Common_DAG_Sinks","CAR_T_Common_DAG","CAR_T_Antiport_Connections","CAR_T_Dual_Inputs","CAR_T_DAG_Short_Branches","CAR_T_DAG_Extended_Branches", ...
    "CAR_T_DAG_Block0","CAR_T_AMP_Free_Branches","CAR_T_Reverse_Block0", ...
    "CAR_T_Forward_Counter_Neuron","CAR_T_Forward_Enzymes"];
for folder=previous
    for root=roots
        file=fullfile(root,folder,'01_Forward_Anderson_Modules.csv');
        if ~isfile(file),continue;end
        try
            T=readtable(file,'TextType','string');
            assert(~isempty(T)&&isequal(T.ModuleID,(1:height(T))') ...
                &&all(T.I_ID==ctx.ids(I)),'Anderson:Catalog','Module IDs or intermediate differ.');
            trial=struct('path',{},'linear',{},'pairLoss',{},'flux',{},'net',{},'feed',{},'parts',{});
            for k=1:height(T)
                p=savedReactionPath(T.ProductionReactionIDs(k),ctx);
                l=savedReactionPath(T.LinearLossID(k),ctx);
                q=savedReactionPath(T.PairLossID(k),ctx);
                x=str2double(split(string(T.FluxMultipliers(k)),';'));
                rx=[p l q];support=unique(vertcat(ctx.parts{rx}));
                assert(isscalar(l)&&isscalar(q)&&all(ctx.known(rx)) ...
                    &&all(endsWith(ctx.ids(support),"[in]")) ...
                    &&numel(x)==numel(p)&&all(isfinite(x)&x>0) ...
                    &&moduleIsolated(p,l,q,I,ctx),'Anderson:Catalog','A saved module differs from the model.');
                A=ctx.A(:,p);B=ctx.B(:,p);net=(B-A)*x;
                internal=any(A>1e-8,2)&any(B>1e-8,2)&~ctx.currency;
                internal(I)=false;
                [sl,okL]=primitiveReactionScale(ctx.A(:,l),ctx.B(:,l));
                [sq,okQ]=primitiveReactionScale(ctx.A(:,q),ctx.B(:,q));
                assert(all(abs(net(internal))<1e-8)&&abs(A(I,:)*x-1)<1e-8 ...
                    &&abs(B(I,:)*x-2)<1e-8&&okL&&okQ ...
                    &&abs(ctx.A(I,l)*sl-1)<1e-8&&ctx.B(I,l)<1e-8 ...
                    &&abs(ctx.A(I,q)*sq-2)<1e-8 ...
                    &&(ctx.B(I,q)<1e-8||abs(ctx.B(I,q)*sq-1)<1e-8), ...
                    'Anderson:Catalog','Saved stoichiometry does not hold on the current model.');
                net(abs(net)<1e-8)=0;
                trial(k)=struct('path',p,'linear',l,'pairLoss',q,'flux',x,'net',net, ...
                    'feed',find(net<-1e-8&~ctx.currency),'parts',support);
            end
            coverageFile=fullfile(root,folder,'01_Forward_Core_Coverage.csv');
            if isfile(coverageFile)
                audit=readtable(coverageFile,'TextType','string');
                audit.LimitReached=ismember(lower(string(audit.LimitReached)),["1","true"]);
            else
                % Coverage was not supplied. Treat completeness as unknown.
                audit=table(false,false,'VariableNames',{'LimitReached','CoverageKnown'});
            end
            modules=trial;
            fprintf('Validated %d existing CoA modules against current model | %s.\n',numel(trial),file);
            return;
        catch problem
            warning('Anderson:Catalog','Could not reuse %s (%s).',file,problem.message);
        end
    end
end
end

function path=savedReactionPath(ids,ctx)
[ok,path]=ismember(split(string(ids),';'),ctx.names(ctx.rx));
assert(all(ok),'Anderson:Catalog','A saved reaction is missing or is not forward.');
path=path(:)';
end

function [modules,T,audit]=findForwardModules(I,ctx,mem,cfg)
% Screen the losses first. For each pair-loss, retain only closures that
% leave at least one independent single-copy removal available.
a=full(ctx.A(I,:));b=full(ctx.B(I,:));
inside=endsWith(ctx.ids,"[in]");
enzyme=ctx.known(:)'&~cellfun(@isempty,ctx.parts(:))';
enzyme(ctx.counterDrainOnly)=false;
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
    rows(k,:)={k,ctx.ids(I),rxText(p,ctx),numel(p),fluxText(m.flux,';'), ...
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

function [spec,T,coverage,capped]=findAntiportInterfaces(modules,mem,I,ctx,G,cfg)
% Search transport and canceller roles independently. The signal is the
% exchanged counter-substrate. The imported cargo is the precursor/feed.
spec=struct('module',{},'s',{},'f',{},'S',{},'F',{},'sRoute',{},'fRoute',{}, ...
    'sSupply',{},'fSupply',{});
rows=cell(0,27);audit=cell(numel(modules),10);tests=0;capped=false;
[inputPorts,gatePorts]=deal(cell(numel(ctx.ids),1));
for j=1:numel(mem)
    inputPorts{mem(j).inner}(end+1)=j;
    if ~mem(j).pureExchange||isempty(mem(j).counters)||any(ismember(mem(j).parts,ctx.branchAMP)),continue;end
    gatePorts{mem(j).inner}(end+1)=j;
end
inside=endsWith(ctx.ids,"[in]");
domain=ctx.known&~full(any(ctx.A(~inside,:)+ctx.B(~inside,:)>1e-8,1))';
adapterCfg=cfg;
adapterCfg.maxSteps=cfg.maxGateAdapterSteps;
adapterCfg.maxRoutesPerEndpoint=cfg.maxGateRoutesPerEndpoint;
for k=1:numel(modules)
    if capped
        audit(k,:)={k,0,0,0,0,0,0,false,true,"not_evaluated_after_pair_cap"};
        continue;
    end
    m=modules(k);
    fFeeds=find(ctx.A(:,m.linear)-ctx.B(:,m.linear)>1e-8&~ctx.currency);
    [ss,sa]=findGateLinks(setdiff(m.feed,I),m,mem,gatePorts,domain,ctx,G,adapterCfg);
    [ff,fa]=findGateLinks(setdiff(fFeeds,I),m,mem,gatePorts,domain,ctx,G,adapterCfg);
    initial=tests;first=numel(spec);
    for s=reshape(ss,1,[])
        for f=reshape(ff,1,[])
            if tests>=cfg.maxMembraneTests
                capped=true;break;
            end
            tests=tests+1;
            if any(ismember(s.native,f.native))||~isempty(intersect(s.parts,f.parts)),continue;end
            parts=union(m.parts,union(s.parts,f.parts));
            st=mem(s.port);ft=mem(f.port);
            used=[ctx.rx([m.path(:);m.linear;m.pairLoss]);st.rx;ft.rx; ...
                ctx.rx(s.route.path(:));ctx.rx(f.route.path(:))];
            native=ctx.model.nativeID(used);
            for S=reshape(setdiff(st.counters,I),1,[])
                sSupply=findSignalInlets(S,parts,native,mem,inputPorts,ctx);
                sTerminal=hasForwardBranchTerminals(S,parts,used,ctx);
                for F=reshape(setdiff(ft.counters,I),1,[])
                    if numel(spec)>=cfg.maxAntiportPairs
                        capped=true;break;
                    end
                    fSupply=findSignalInlets(F,parts,native,mem,inputPorts,ctx);
                    fTerminal=hasForwardBranchTerminals(F,parts,used,ctx);
                    spec(end+1)=struct('module',k,'s',s.port,'f',f.port,'S',S,'F',F, ...
                        'sRoute',s.route,'fRoute',f.route,'sSupply',sSupply,'fSupply',fSupply); %#ok<AGROW>
                    rows(end+1,:)={numel(spec),k,ctx.ids(S),ctx.ids(st.inner),ctx.ids(s.route.target), ...
                        ctx.model.nativeID(st.rx),st.direction,membraneEquation(st,ctx), ...
                        numel(s.route.path),rxText(s.route.path,ctx),eqText(s.route.path,ctx), ...
                        fluxText(s.route.flux,';'), ...
                        ctx.ids(F),ctx.ids(ft.inner),ctx.ids(f.route.target),ctx.model.nativeID(ft.rx), ...
                        ft.direction,membraneEquation(ft,ctx),numel(f.route.path),rxText(f.route.path,ctx), ...
                        eqText(f.route.path,ctx),fluxText(f.route.flux,';'), ...
                        sTerminal,fTerminal,describeInlets(sSupply,mem,ctx), ...
                        describeInlets(fSupply,mem,ctx),st.direction==1&&ft.direction==1}; %#ok<AGROW>
                end
                if capped,break;end
            end
            if capped,break;end
        end
        if capped,break;end
    end
    status="evaluated";
    if capped,status="pair_cap_reached";end
    audit(k,:)={k,numel(ss),numel(ff),sa.tests+fa.tests,sa.unresolved+fa.unresolved, ...
        tests-initial,numel(spec)-first,sa.capped||fa.capped,capped,status};
    if mod(k,25)==0||k==numel(modules)||capped
        fprintf('Antiport search | module %d/%d | %d pairs retained | %d pair tests.\n', ...
            k,numel(modules),numel(spec),tests);
    end
end
T=cellTable(rows,{'InterfaceID','ModuleID','InsideS','SImportedCargo','ProductionFeed', ...
    'STransportID','STransportDirection','STransportEquation','SAdapterSteps','SAdapterReactionIDs', ...
    'SAdapterEquations','SAdapterFluxMultipliers','InsideF','FImportedCargo','LinearRemovalFeed', ...
    'FTransportID','FTransportDirection','FTransportEquation','FAdapterSteps','FAdapterReactionIDs', ...
    'FAdapterEquations','FAdapterFluxMultipliers','SForwardBranchTerminals','FForwardBranchTerminals', ...
    'SDirectSignalInlets','FDirectSignalInlets','BothTransfersForward'}, ...
    {'double','double','string','string','string','string','double','string','double','string', ...
    'string','string','string','string','string','string','double','string','double','string', ...
    'string','string','logical','logical','string','string','logical'});
coverage=cellTable(audit,{'ModuleID','SLinks','FLinks','AdapterBalanceTests','SolverUnresolved', ...
    'PairTests','PairsRetained','AdapterSearchCapReached','PairSearchCapReached','Status'}, ...
    {'double','double','double','double','double','double','double','logical','logical','string'});
end

function [links,audit]=findGateLinks(feeds,m,mem,ports,domain,ctx,G,cfg)
links=struct('port',{},'route',{},'parts',{},'native',{});
audit=struct('tests',0,'unresolved',0,'capped',false);
baseMotif=struct('rx',ctx.rx([m.path(:);m.linear;m.pairLoss]),'parts',m.parts);
nativeUsed=ctx.model.nativeID(baseMotif.rx);
allowedDomain=domain&~ismember(ctx.model.nativeID(ctx.rx),nativeUsed);
for target=reshape(feeds,1,[])
    % The source restriction is applied independently for each cargo.
    % Here only prohibit consumption of the intended target and other
    % shared metabolites in the canceller.
    allowedBase=allowedDomain&~full(any(ctx.A(setdiff(m.parts,target),:) ...
        +ctx.B(setdiff(m.parts,target),:)>1e-8,1))'&full(ctx.A(target,:)<=1e-8)';
    distance=reverseDistances(target,allowedBase,G);
    for cargo=reshape(find(distance<=cfg.maxSteps),1,[])
        for port=reshape(ports{cargo},1,[])
            gate=mem(port);gateNative=ctx.model.nativeID(gate.rx);
            if ismember(gateNative,nativeUsed),continue;end
            if cargo==target
                if ~isempty(setdiff(intersect(gate.parts,m.parts),target)),continue;end
                found=struct('start',cargo,'target',target,'path',[],'trace',cargo,'parts',cargo, ...
                    'flux',zeros(0,1),'net',sparse(numel(ctx.ids),1),'overlap',target);
            else
                if ~isempty(intersect(gate.parts,m.parts)),continue;end
                blocked=setdiff(gate.parts,cargo);
                allowed=allowedBase&ctx.model.nativeID(ctx.rx)~=gateNative ...
                    &~full(any(ctx.A(blocked,:)+ctx.B(blocked,:)>1e-8,1))' ...
                    &full(ctx.B(cargo,:)<=1e-8)';
                [found,scan]=findInterfaceRoutes(cargo,target,allowed,ctx,baseMotif,G,cfg);
                audit.tests=audit.tests+scan.tests;
                audit.unresolved=audit.unresolved+scan.unresolved;
                audit.capped=audit.capped||scan.capped;
            end
            for route=reshape(found,1,[])
                native=[gateNative;ctx.model.nativeID(ctx.rx(route.path(:)))];
                if numel(unique(native))~=numel(native),continue;end
                links(end+1)=struct('port',port,'route',route,'parts',union(gate.parts,route.parts), ...
                    'native',native); %#ok<AGROW>
            end
        end
    end
end
end

function indices=findSignalInlets(signal,parts,native,mem,ports,ctx)
% A gate can receive an already supplied signal on its outer side via
% another carrier. This is a transport-only option, with no delay claim.
indices=[];
for j=reshape(ports{signal},1,[])
    t=mem(j);
    if ismember(ctx.model.nativeID(t.rx),native)||any(ismember(t.parts,ctx.branchAMP)) ...
            ||~isempty(setdiff(intersect(t.parts,parts),[signal t.outer])),continue;end
    indices(end+1)=j; %#ok<AGROW>
end
end

function txt=describeInlets(indices,mem,ctx)
ids=strings(1,numel(indices));
for j=1:numel(indices)
    t=mem(indices(j));
    ids(j)=ctx.model.nativeID(t.rx)+" ("+compose('%+d',t.direction)+")";
end
txt=joinText(ids,';');
end

function txt=membraneEquation(t,ctx)
a=ctx.reportContext.R(:,t.rx);b=ctx.reportContext.P(:,t.rx);
if t.direction<0,[a,b]=deal(b,a);end
txt=equation(a,b,ctx.model);
end

function ok=hasForwardBranchTerminals(target,parts,used,ctx)
ok=false;
producers=ctx.to{target};sinks=ctx.from{target};
producers=producers(ctx.known(producers)&ctx.hasEC(producers)&ctx.branchAllows(producers));
sinks=sinks(ctx.known(sinks)&ctx.hasEC(sinks)&ctx.branchAllows(sinks));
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

function [mem,exports]=forwardMembranes(A,B,ids,lb,ub,known,idx,currency)
mem=struct('outer',{},'inner',{},'rx',{},'direction',{},'parts',{},'counters',{},'pureExchange',{});
exports=struct('outer',{},'inner',{},'rx',{},'direction',{},'parts',{});
cyt=endsWith(ids,"[cyt]");inner=endsWith(ids,"[in]");
[hasIn,other]=ismember(replace(ids,"[cyt]","[in]"),ids);
[hasOut,cytCopy]=ismember(replace(ids,"[in]","[cyt]"),ids);
pairedOutside=find(cyt&hasIn);
pairedInside=other(pairedOutside);
unpaired=setdiff((1:numel(ids))',[pairedOutside;pairedInside]);
for o=reshape(idx,1,[])
    if ~known(o),continue;end
    net=B(:,o)-A(:,o);
    % Require the exchange gates to change compartment only. This also
    % checks transported currencies, including any coupled proton.
    pureExchange=all(abs(net(pairedOutside)+net(pairedInside))<=1e-8) ...
        &&all(abs(net(unpaired))<=1e-8);
    parts=find(A(:,o)+B(:,o)>1e-8&~currency);
    for d=[1 -1]
        if (d==1&&ub(o)<=0)||(d==-1&&lb(o)>=0),continue;end
        n=net*d;
        back=find(inner&hasOut&~currency&n<-1e-8);
        back=back(n(cytCopy(back))>1e-8&abs(n(back)+n(cytCopy(back)))<1e-8);
        if pureExchange
            for v=reshape(back,1,[])
                exports(end+1)=struct('outer',cytCopy(v),'inner',v,'rx',o,'direction',d, ...
                    'parts',parts); %#ok<AGROW>
            end
        end
        for u=reshape(find(cyt&hasIn&~currency&n<-1e-8),1,[])
            v=other(u);
            if ~inner(v)||n(v)<=1e-8||abs(n(u)+n(v))>1e-8,continue;end
            mem(end+1)=struct('outer',u,'inner',v,'rx',o,'direction',d, ...
                'parts',parts,'counters',back,'pureExchange',pureExchange); %#ok<AGROW>
        end
    end
end
end

function a=runForwardInterface(folder,ctx,G,inputCtx,G0,m,spec,mem,I,cfg,exports)
st=mem(spec.s);ft=mem(spec.f);
motif=forwardMotif(m,st,ft,spec,I,ctx);
scaffold=forwardScaffold(m,st,ft,spec,ctx);
writetable(describeSignalSupply(spec,mem,ctx),fullfile(folder,'03_Direct_Signal_Supply.csv'));
[slow,ss,sa,sd,sSinks]=findBranchRails(motif.S,motif,ctx,cfg,"S",cfg.slowBranchReactions);
[fast,fs,fa,fd]=findBranchRails(motif.F,motif,ctx,cfg,"F",cfg.fastBranchReactions);
writetable(scaffold,fullfile(folder,'03_Anderson_Motif.csv'));
writetable([sa;fa],fullfile(folder,'04_Branch_Terminal_Audit.csv'));
writetable([sd;fd],fullfile(folder,'04_Branch_Depth_Coverage.csv'));

dag=poolIndex(ctx.ids,"dag_hs[cyt]");
% Attach eligible sinks to direct S inlets independently of the search
% for an enclosed producer. Both the inlet and the sink participate in
% all subsequent overlap, reaction reuse and control checks.
slow=addDirectSignalOptions(slow,motif.S,spec.sSupply,sSinks,ctx);
fast=addDirectSignalOptions(fast,motif.F,spec.fSupply,[],ctx);
writetable(describeBranchRails(slow,fast,ctx),fullfile(folder,'04_Branch_Rails.csv'));
fprintf('Common DAG | %d S enzyme arms, %d F enzyme arms. Searching DAG to S.\n',ss.Kept,fs.Kept);
[dagRoutesS,SL,SA]=searchArmConnectors(dag,[],slow,mem,motif,G0,inputCtx,cfg,spec.sSupply);
writetable(describeRoutes(dagRoutesS,inputCtx,"DAG_to_S_carrier",true),fullfile(folder,'08_DAG_to_S_Routes.csv'));
writetable(SL,fullfile(folder,'08_DAG_to_S_Links.csv'));
writetable(SA,fullfile(folder,'08_DAG_to_S_Coverage.csv'));
fprintf('Common DAG | %d DAG-to-S links. Searching DAG to F.\n',height(SL));
amp=poolIndex(ctx.ids,["amp[cyt]","amp[in]"]);
fastCfg=cfg;fastCfg.maxSteps=cfg.maxFastConnectorSteps;
[dagRoutesF,FL,FA]=searchArmConnectors(dag,amp,fast,mem,motif,G0,inputCtx,fastCfg,spec.fSupply);
writetable(describeRoutes(dagRoutesF,inputCtx,"DAG_to_F_carrier",true),fullfile(folder,'08_DAG_to_F_Routes.csv'));
writetable(FL,fullfile(folder,'08_DAG_to_F_Links.csv'));
writetable(FA,fullfile(folder,'08_DAG_to_F_Coverage.csv'));
[branches,BT,bs]=joinCommonDAGArms(dag,slow,fast,mem,SL,FL,dagRoutesS,dagRoutesF,inputCtx,ctx,cfg);
writetable(BT,fullfile(folder,'04_Matched_Branches.csv'));
fprintf('Common DAG | %d DAG-to-F links | %d isolated S/F pairs.\n',height(FL),height(BT));

[plans,membraneCoverage]=searchMembraneOutputs(exports,ctx,G,motif,cfg);
writetable(describeMembranePlans(plans,ctx),fullfile(folder,'09_Membrane_Output_Plans.csv'));
writetable(membraneCoverage,fullfile(folder,'09_Membrane_Output_Coverage.csv'));
fprintf('Membrane output | %d receiver plans. Searching compatible counter/neuron paths.\n',numel(plans));
[counters,C,neurons,N,ca,nv,entryAudit,cs]=findCounterNeuronPairs(motif,ctx,cfg,plans);
writetable(nv,fullfile(folder,'06_Membrane_Neuron_Search_Coverage.csv'));
membraneLimit=cs.LimitReached||any(nv.StateLimitReached|nv.CandidateLimitReached) ...
    ||any(membraneCoverage.SearchCapReached);
hasMembraneNeurons=~isempty(N);
fprintf('Membrane output | %d compatible neuron/export candidates | %d unresolved balance tests.\n', ...
    height(N),sum(nv.BalanceSolverUnresolved));
[designs,ds]=joinDesigns(branches,neurons,counters,ctx,cfg);
if hasMembraneNeurons
    [g,links]=linkMembraneConnectors(neurons,ctx);
    outc=membraneCoverage;routeRole="Cytosolic_GSH_after_export";
else
    [counters,C,neurons,N,ca,nv,entryAudit,cs]=findCounterNeuronPairs(motif,ctx,cfg);
    [designs,ds]=joinDesigns(branches,neurons,counters,ctx,cfg);
    gsh=poolIndex(ctx.ids,"gthrd[in]");gssg=poolIndex(ctx.ids,"gthox[in]");
    [g,outc]=searchGlutathioneOutputs(gsh,gssg,N,ctx,motif,G,cfg);
    links=linkNeuronOutputs(g,neurons,counters,C,N,ctx);
    routeRole="Enclosed_GSH_fallback";
end
[connected,joinCapped]=joinInterfaces(designs,branches,N,g,links,ctx,cfg);
complete=connected(connected.DelayArmsAssigned&hasMembraneNeurons,:);
writetable(C,fullfile(folder,'05_Counter_Candidates.csv'));
writetable(ca,fullfile(folder,'05_Counter_Formation_Audit.csv'));
writetable(N,fullfile(folder,'06_Neuron_Candidates.csv'));
writetable(nv,fullfile(folder,'06_Neuron_Search_Coverage.csv'));
writetable(entryAudit,fullfile(folder,'06_Neuron_Entry_Audit.csv'));
writetable(designs,fullfile(folder,'07_Branch_Counter_Neuron_Designs.csv'));
writetable(struct2table([ss;fs;bs;cs;ds]),fullfile(folder,'07_Design_Coverage.csv'));
writetable(describeRoutes(g,ctx,routeRole),fullfile(folder,'09_Glutathione_Routes.csv'));
writetable(outc,fullfile(folder,'09_Glutathione_Coverage.csv'));
writetable(links,fullfile(folder,'09_Glutathione_Neuron_Links.csv'));
writetable(connected,fullfile(folder,'10_DAG_To_Glutathione_Connections.csv'));
writetable(complete,fullfile(folder,'10_Complete_Designs.csv'));
file=fullfile(folder,'Step_2_Results.txt');
writeInnerReport(file,inputCtx,motif,scaffold,slow,fast,mem,branches,designs,counters,neurons,C,N, ...
    dagRoutesS,dagRoutesF,SL,FL,g,links,connected,joinCapped,cfg);
neuronLimit=any(nv.StateLimitReached|nv.CandidateLimitReached);
a=struct('branchPairs',height(BT),'counterCount',height(C),'neuronCount',height(N), ...
    'sRails',ss.Kept,'fRails',fs.Kept,'dagRoutesS',numel(dagRoutesS),'dagRoutesF',numel(dagRoutesF), ...
    'dagArmsS',numel(unique(SL.RailID(~SL.DirectSignalInlet))), ...
    'dagArmsF',numel(unique(FL.RailID(~FL.DirectSignalInlet))), ...
    'sDirectLinks',nnz(SL.DirectSignalInlet),'fDirectLinks',nnz(FL.DirectSignalInlet), ...
    'delayPairs',nnz(BT.DelayArmsAssigned),'connectedCount',height(connected), ...
    'sSinkPairs',nnz(BT.SSinkReactionID~=""),'membraneCount',height(connected)*hasMembraneNeurons, ...
    'independentNeurons',sum(N.DrainMode=="IndependentDrain"), ...
    'sharedNeurons',sum(N.DrainMode=="NeuronEntryDrain"),'neuronLimit',neuronLimit, ...
    'completeCount',height(complete),'stageLimit',any([ss.LimitReached,fs.LimitReached,bs.LimitReached, ...
    cs.LimitReached,ds.LimitReached,joinCapped,neuronLimit,membraneLimit]) ...
    ||any(SA.SearchCapReached)||any(FA.SearchCapReached)||any(outc.SearchCapReached),'reportFile',file);
end

function arms=addDirectSignalOptions(arms,signal,ports,sinks,ctx)
if isempty(ports),return;end
for sink=reshape(sinks,1,[])
    arms(end+1)=struct('id',numel(arms)+1,'input',signal,'trace',signal, ...
        'signal',signal,'path',sink,'parts',ctx.parts{sink},'directInlet',true); %#ok<AGROW>
end
% Keep the same transport-only option if all sink variants fail the join.
arms(end+1)=struct('id',numel(arms)+1,'input',signal,'trace',signal, ...
    'signal',signal,'path',[],'parts',signal,'directInlet',true);
end

function motif=forwardMotif(m,st,ft,spec,I,ctx)
rr=ctx.rx([m.path(:);m.linear;m.pairLoss;spec.sRoute.path(:);spec.fRoute.path(:)]);
[~,outer]=ismember(replace(ctx.ids([spec.S spec.F]),"[in]","[cyt]"),ctx.ids);
motif=struct('I',I,'S',spec.S,'F',spec.F,'SFeed',spec.sRoute.target,'FFeed',spec.fRoute.target, ...
    'SOuter',outer(1),'FOuter',outer(2), ...
    'sTrace',spec.sRoute.trace,'fTrace',spec.fRoute.trace, ...
    'rx',[st.rx;ft.rx;rr(:)], ...
    'parts',union(m.parts,union(union(st.parts,ft.parts),union(spec.sRoute.parts,spec.fRoute.parts))));
end

function T=forwardScaffold(m,st,ft,spec,ctx)
n=numel(m.path);
sp=spec.sRoute.path(:);fp=spec.fRoute.path(:);
rr=ctx.rx([sp;fp;m.path(:);m.linear;m.pairLoss]);
rx=[st.rx;ft.rx;rr(:)];
ds=[st.direction;ft.direction;ctx.direction([sp;fp]);ones(n+2,1)];
role=["r_T_S";"r_T_F";reshape(numberedLabels("r_T_S_adapter_",numel(sp)),[],1); ...
    reshape(numberedLabels("r_T_F_adapter_",numel(fp)),[],1); ...
    reshape(numberedLabels("r_I_production_",n),[],1);"r_I_linear_removal";"r_I_quadratic_removal"];
weights=[NaN;NaN;spec.sRoute.flux(:);spec.fRoute.flux(:);m.flux(:);NaN;NaN];
eq=strings(numel(rx),1);
for k=1:numel(rx)
    eq(k)=membraneEquation(struct('rx',rx(k),'direction',ds(k)),ctx);
end
T=table(role,rx,ctx.model.nativeID(rx),ds,eq,weights, ...
    'VariableNames',{'Role','Index','ReactionID','Direction','Equation','CoreFluxMultiplier'});
end

function T=describeSignalSupply(spec,mem,ctx)
rows=cell(0,7);
for arm=["S","F"]
    signal=spec.S;ports=spec.sSupply;
    if arm=="F",signal=spec.F;ports=spec.fSupply;end
    for j=reshape(ports,1,[])
        t=mem(j);
        rows(end+1,:)={arm,ctx.ids(signal),ctx.ids(t.outer),ctx.model.nativeID(t.rx), ...
            t.direction,membraneEquation(t,ctx),"requires_supplied_signal_and_transport_cosubstrates"}; %#ok<AGROW>
    end
end
T=cellTable(rows,{'Arm','InternalSignalID','ExternalSignalID','InletReactionID','Direction','Equation','Status'}, ...
    {'string','string','string','string','double','string','string'});
end

function writeForwardSummary(file,ctx,modules,moduleCount,T,local,root,audit,screenLimit,I,cfg,interfaces)
[fid,message]=fopen(file,'wt','n','UTF-8');
assert(fid>=0,'Anderson:Report','Could not write %s: %s',file,message);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
report(fid,'BLOCK 0 -> FAST/SLOW BRANCHES -> ANDERSON CANCELLER -> CONSUMING COUNTER -> ONE CONSUMING NEURON -> GLUTATHIONE');
report(fid,'Direction policy: Block 0 can use model-permitted reverse cytosolic enzymes. All other enzymes use +1 relative to model.S. Transport follows model bounds.');
report(fid,'Input policy: one cytosolic DAG pool supplies two distinct connectors and inlet carriers for S and F.');
report(fid,sprintf('The membrane search requires %s as the neuron output, a separate removal reaction, and a cytosolic GSH connector.',cfg.neuronOutputPoolID));
report(fid,sprintf('The counter search requires a distinct r_cr and keeps %s as r_Nf.',cfg.neuronEntryReactionID));
report(fid,['Buffered pools for the neuron search: ' char(joinText(ctx.ids(ctx.neuronBufferedPools),'; '))]);
report(fid,sprintf('Compatible antiport/canceller pairs: %d. Maximum forward adapter steps per feed: %d.', ...
    height(interfaces),cfg.maxGateAdapterSteps));
report(fid,'See 02_Antiport_Connections.csv for partial interface pairs and 02_Antiport_Coverage.csv for search bounds.');
report(fid,'Direct S inlets are also tested with independent single-copy chemical sinks. A sink alone gives no enclosed enzyme delay arm.');
report(fid,sprintf('Forward CoA modules: %d; membrane configurations tested downstream: %d; complete designs: %d.', ...
    moduleCount,height(T),sum(T.CompleteDesigns)));
report(fid,sprintf('Core coverage cap reached: %d; membrane screen or retention cap reached: %d.', ...
    any(audit.LimitReached),screenLimit));
if ismember('CoverageKnown',audit.Properties.VariableNames)&&~all(audit.CoverageKnown)
    report(fid,'The reused CoA catalog has no accompanying core coverage data.');
end
if height(interfaces)>height(T)
    report(fid,sprintf('Downstream search was limited to the first %d ranked pairs.',height(T)));
end
if ~isempty(local)
    [~,ix]=sortrows([-T.MembraneGSHConnections -T.CompleteDesigns -T.DAGToGlutathioneConnections -T.PairsWithBothDelayArms ...
        -T.PairsWithSSink -T.MatchedBranchPairs -T.SRailsWithDAG -T.DAGToSDirectInletLinks -T.FRailsWithDAG ...
        -T.ForwardNeurons T.InterfaceID]);
    report(fid,sprintf('Best retained interface: %d. Full per-interface reports are in %s.',T.InterfaceID(ix(1)),root));
    report(fid,fileread(local{ix(1)}.reportFile));
elseif ~isempty(modules)
    m=modules(1);r=ctx.reportContext;r.signalIndices=I;r.signalLabels="I";
    step2Section(fid,'CANDIDATE 1 | PARTIAL PARENT, NOT A COMPLETE CIRCUIT');
    report(fid,'SIGNAL METABOLITE MAP');step2Signal(fid,'I',I,r.model);
    report(fid,'No isolated pair of antiports was retained in the configured search.');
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
        r=addCounterRemovalProducts(r,counter,ctx);
        r=addNeuronRemovalProducts(r,nn,ctx);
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

function [ctx,mem,inputCtx,exports]=prepareForwardModel(model,base,comp,R,P,known,sbmlEC,cfg)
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
[mem,exports]=forwardMembranes(A,B,ids,low,high,present,ni+no+(1:nt),currency);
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
ctx.counterDrainOnly=[];
if cfg.includeCuratedSPHK1Drain,ctx=addCuratedCounterDrain(ctx);end
% Use gross sides so that even a reaction with zero net AMP turnover
% is excluded from the branch stages. Block 0 has its own graph.
ctx.neuronBufferedPools=find(ismember(ids,cfg.neuronBufferedPoolIDs));
ctx.branchAMP=poolIndex(ids,["amp[cyt]","amp[in]"]);
ctx.branchAllows=~full(any(ctx.A(ctx.branchAMP,:)+ctx.B(ctx.branchAMP,:)>1e-8,1))';
ctx.branchAllows(ctx.counterDrainOnly)=false;
% Keep every forward orientation at the same index for report and join
% lookups. Only Block 0 gets the extra reverse columns and uses their graph.
outside=(ni+(1:no))';
reverse=outside(low(outside)<0&present(outside));
reverseParts=cell(numel(reverse),1);
for j=1:numel(reverse)
    reverseParts{j}=find(A(:,reverse(j))+B(:,reverse(j))>1e-8&~currency);
end
inputCtx=struct('ids',ids,'names',ctx.names,'model',ctx.model,'rx',[ctx.rx;reverse], ...
    'direction',[ctx.direction;-ones(numel(reverse),1)],'A',[ctx.A B(:,reverse)],'B',[ctx.B A(:,reverse)], ...
    'known',[ctx.known;present(reverse)],'currency',currency,'parts',{[ctx.parts;reverseParts]}, ...
    'counterDrainOnly',ctx.counterDrainOnly,'reportContext',ctx.reportContext);
end

function ctx=addCuratedCounterDrain(ctx)
% Human SPHK1, UniProt Q9NYA1 and Rhea:35847 (EC 2.7.1.91).
% This forward reaction is curated separately from the Puniya model.
compounds=["sphings[in]","atp[in]","sphs1p[in]","adp[in]","h[in]"];
[present,ix]=ismember(compounds,ctx.ids);
if ~all(present)
    warning('Anderson:CounterDrain','SPHK1 r_cr unavailable. Missing pools: %s.', ...
        joinText(compounds(~present),', '));
    return;
end
id="SPHK1_COUNTER_CURATED";
gene="8877";
ec="2.7.1.91";
j=numel(ctx.model.nativeID)+1;
model=ctx.model;
model.rxns{j,1}=char(id);
model.nativeID(j,1)=id;
model.rxnNames{j,1}='Human sphingosine kinase 1';
model.grRules{j,1}=char(gene);
model.rules{j,1}='';
model.genes=cellstr(string(model.genes(:)));
if ~any(string(model.genes)==gene),model.genes{end+1,1}=char(gene);end
ctx.model=model;
ctx.names(j,1)=id;
ctx.reportContext.model=model;
ctx.reportContext.R(ix(1:2),j)=1;
ctx.reportContext.P(ix(3:5),j)=1;
ctx.reportContext.codes{j,1}=ec;
ctx.ec{j,1}=ec;
ctx.genes{j,1}=gene;

% Keep this orientation out of the general conversion adjacency lists.
% Only the counter-drain search considers it as an extra consumer.
o=numel(ctx.rx)+1;
ctx.rx(o,1)=j;
ctx.direction(o,1)=1;
ctx.A(:,o)=ctx.reportContext.R(:,j);
ctx.B(:,o)=ctx.reportContext.P(:,j);
ctx.known(o,1)=true;
ctx.hasEC(o,1)=true;
ctx.scale(o,1)=1;
ctx.parts{o,1}=find(ctx.A(:,o)+ctx.B(:,o)>1e-8&~ctx.currency);
ctx.oneIn{o,1}=ix(1);
ctx.oneOut{o,1}=ix(3);
ctx.counterDrainOnly=o;
end


function indices=poolIndex(ids,requested)
[ok,indices]=ismember(requested,ids);
assert(all(ok),'Anderson:Model','Missing required IDs: %s.',joinText(requested(~ok),', '));
end


function [branches,T,scan]=joinCommonDAGArms(dag,slow,fast,mem,SL,FL,dagRoutesS,dagRoutesF,inputCtx,ctx,cfg)
branches=struct('slow',{},'fast',{},'dagRouteS',{},'dagRouteF',{},'rx',{}, ...
    'parts',{},'controlledRx',{},'memS',{},'memF',{},'delayArmsAssigned',{},'sSinkAssigned',{});
rows=cell(0,22);scan=searchCount("common_DAG_pairs");
for i=1:height(SL)
    s=slow(SL.RailID(i));sRoute=dagRoutesS(SL.RouteID(i));
    u=mem(SL.MembraneIndex(i));
    slowRx=[ctx.rx(s.path(:));inputCtx.rx(sRoute.path(:));u.rx];
    slowParts=union(u.parts,union(s.parts,sRoute.parts));
    sSink="";sProducts="";
    if ~isempty(s.path)
        sSink=rxText(s.path(end),ctx);
        sProducts=joinText(ctx.ids(sinkSignalProducts(s.path(end),ctx)),';');
    end
    for j=1:height(FL)
        if scan.Tests>=cfg.maxBranchPairTests||numel(branches)>=cfg.maxBranchPairs
            scan.LimitReached=true;break;
        end
        scan.Tests=scan.Tests+1;
        f=fast(FL.RailID(j));fRoute=dagRoutesF(FL.RouteID(j));t=mem(FL.MembraneIndex(j));
        fastRx=[ctx.rx(f.path(:));inputCtx.rx(fRoute.path(:));t.rx];
        fastParts=union(t.parts,union(f.parts,fRoute.parts));
        controlledRx=ctx.rx([s.path(:);f.path(:)]);
        if sRoute.start~=dag||fRoute.start~=dag ...
                ||any(ismember(ctx.model.nativeID(slowRx),ctx.model.nativeID(fastRx))) ...
                ||~isempty(setdiff(intersect(slowParts,fastParts),dag)) ...
                ||~controlsOK(controlledRx,ctx),continue;end
        delays=~SL.DirectSignalInlet(i)&&~FL.DirectSignalInlet(j);
        branches(end+1)=struct('slow',s.id,'fast',f.id,'dagRouteS',SL.RouteID(i), ...
            'dagRouteF',FL.RouteID(j),'rx',[slowRx;fastRx],'parts',union(slowParts,fastParts), ...
            'controlledRx',controlledRx,'memS',u,'memF',t,'delayArmsAssigned',delays, ...
            'sSinkAssigned',~isempty(s.path)); %#ok<AGROW>
        rows(end+1,:)={numel(branches),s.id,f.id,SL.RouteID(i),FL.RouteID(j),ctx.ids(s.input), ...
            ctx.ids(t.outer),ctx.ids(f.input),ctx.model.nativeID(t.rx),t.direction, ...
            numel(s.path),numel(f.path),ctx.ids(u.outer),ctx.ids(u.inner), ...
            ctx.model.nativeID(u.rx),u.direction,ctx.ids(dag), ...
            SL.DirectSignalInlet(i),FL.DirectSignalInlet(j),delays,sSink,sProducts}; %#ok<AGROW>
    end
    if scan.LimitReached,break;end
end
scan.Kept=numel(branches);
T=cellTable(rows,{'BranchPairID','SlowRailID','FastRailID','DAGRouteS_ID','DAGRouteF_ID', ...
    'EnclosedSInput','CytosolicFCarrier','EnclosedFInput','FInputTransportReactionID', ...
    'FInputTransportDirection','SlowReactions','FastReactions','CytosolicSCarrier', ...
    'EnclosedSCarrier','SInputTransportReactionID','SInputTransportDirection','SharedInputID', ...
    'SDirectSignalInlet','FDirectSignalInlet','DelayArmsAssigned','SSinkReactionID','SSinkProductIDs'}, ...
    {'double','double','double','double','double','string','string','string','string','double', ...
    'double','double','string','string','string','double','string','logical','logical','logical','string','string'});
end

function writeInnerReport(file,ctx,motif,scaffold,slow,fast,mem,branches,D,counters,neurons,C,N, ...
    dagRoutesS,dagRoutesF,SL,FL,outputs,links,connected,joinCapped,cfg)
[fid,message]=fopen(file,'wt','n','UTF-8');
assert(fid>=0,'Anderson:Report','Could not open %s: %s',file,message);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
report(fid,'COMMON CYTOSOLIC DAG INPUT -> S/F -> ANDERSON -> COUNTER -> NEURON -> GLUTATHIONE');
report(fid,'The two Block 0 connectors use the same cytosolic DAG pool and distinct inlet carriers.');
report(fid,'Both S and F signal pools are enclosed. Each output antiport exchanges its signal for a separate imported feed or precursor.');
report(fid,'Direct S signal inlets can have an independent chemical sink. Sink IDs and products are recorded in 04_Matched_Branches.csv.');
report(fid,'S and F are forward only and AMP-free. Block 0S may use AMP. Block 0F excludes AMP.');
report(fid,'The two Block 0 connectors may use model-permitted reverse cytosolic enzyme reactions.');
report(fid,sprintf('The membrane search uses %s as m_Nd_1. An independent reaction and the GSH connector consume it in parallel.',cfg.neuronOutputPoolID));
report(fid,sprintf('Membrane-output search | up to %d enclosed conversions across the neuron and connector, plus up to %d cytosolic receiver reactions.', ...
    cfg.neuronMaxDepth,cfg.maxReceiverSteps));
report(fid,sprintf('Enzyme delay arms use %d S reactions and %d F reactions, including their respective sinks.', ...
    cfg.slowBranchReactions,cfg.fastBranchReactions));
report(fid,sprintf('Connector bounds | DAG to S %d reactions | DAG to F %d reactions before transport.', ...
    cfg.maxSteps,cfg.maxFastConnectorSteps));
step2Section(fid,'SEARCH COUNTS');
report(fid,sprintf('DAG links to S %d (direct signal inlets %d) | DAG links to F %d (direct signal inlets %d).', ...
    height(SL),nnz(SL.DirectSignalInlet),height(FL),nnz(FL.DirectSignalInlet)));
report(fid,sprintf('Isolated common-DAG pairs %d | pairs with a chemical S sink %d | pairs with two delay arms %d | counter/neuron matches %d.', ...
    numel(branches),nnz([branches.sSinkAssigned]),nnz([branches.delayArmsAssigned]),height(D)));
membraneOutput=isfield(outputs,'transport');
report(fid,sprintf('DAG-to-glutathione connections %d | complete membrane designs with two delay arms %d | output join cap reached %d.', ...
    height(connected),nnz(connected.DelayArmsAssigned&membraneOutput),joinCapped));
if ~membraneOutput
    report(fid,'No membrane neuron was retained. The enclosed GSH search provides diagnostic candidates.');
end
report(fid,'See 06_Membrane_Neuron_Search_Coverage.csv and 09_Membrane_Output_Coverage.csv for search bounds.');
printCounterSummary(fid,C,N);

if ~isempty(branches)
    if ~isempty(connected)
        costs=arrayfun(@(k)numel(dagRoutesS(k).path),connected.DAGRouteS_ID) ...
            +arrayfun(@(k)numel(dagRoutesF(k).path),connected.DAGRouteF_ID) ...
            +arrayfun(@(k)numel(outputs(k).flux),connected.OutputRouteID);
        withSink=[branches(D.BranchPairID(connected.Stage7DesignID)).sSinkAssigned];
        [~,order]=sortrows([-double(connected.DelayArmsAssigned),-double(withSink(:)),costs(:)]);
    else
        order=unique([D.BranchPairID(:);find([branches.delayArmsAssigned])';(1:numel(branches))'],'stable');
        hasSink=[branches(order).sSinkAssigned];
        order=[order(hasSink(:));order(~hasSink(:))];
    end
    for rank=1:min(10,numel(order))
        g=[];c=[];n=[];nr=N([],:);cid=0;status="COMMON-DAG INPUTS CONNECTED";
        if isempty(connected)
            k=order(rank);d=find(D.BranchPairID==k,1);
        else
            v=connected(order(rank),:);d=v.Stage7DesignID;
            k=D.BranchPairID(d);g=outputs(v.OutputRouteID);
            if ~membraneOutput
                status="ENCLOSED GSH DIAGNOSTIC CONNECTION";
            elseif v.DelayArmsAssigned
                status="COMPLETE STRUCTURAL CIRCUIT";
            else
                status="DAG-TO-GLUTATHIONE STRUCTURAL CONNECTION";
            end
        end
        b=branches(k);
        if ~isempty(d)
            nn=D.NeuronID(d);n=neurons(nn);c=counters(n.counter);cid=C.CounterID(n.counter);nr=N(nn,:);
            if isempty(g)
                for j=reshape(links.OutputRouteID(links.NeuronID==N.NeuronID(nn)),1,[])
                    trial=outputs(j);
                    if outputFitsBranch(trial,b,ctx)
                        g=trial;break;
                    end
                end
            end
        end
        printInnerCandidate(fid,rank,ctx,motif,scaffold,slow(b.slow),fast(b.fast),b.memS,b.memF, ...
            dagRoutesS(b.dagRouteS),dagRoutesF(b.dagRouteF),c,cid,n,nr,g,status);
    end
else
    report(fid,'No isolated common-DAG S/F pair was retained. The candidate sections below show individual arms.');
    rank=0;
    for k=reshape(unique(SL.RailID,'stable'),1,[])
        j=find(SL.RailID==k,1);rank=rank+1;
        printInnerCandidate(fid,rank,ctx,motif,scaffold,slow(k),[],mem(SL.MembraneIndex(j)),[], ...
            dagRoutesS(SL.RouteID(j)),[],[],0,[],N([],:),[],"PARTIAL CANDIDATE");
        if rank==5,break;end
    end
    countF=0;
    for k=reshape(unique(FL.RailID,'stable'),1,[])
        j=find(FL.RailID==k,1);rank=rank+1;countF=countF+1;
        printInnerCandidate(fid,rank,ctx,motif,scaffold,[],fast(k),[],mem(FL.MembraneIndex(j)), ...
            [],dagRoutesF(FL.RouteID(j)),[],0,[],N([],:),[],"PARTIAL CANDIDATE");
        if countF==5,break;end
    end
    if rank==0
        printInnerCandidate(fid,1,ctx,motif,scaffold,[],[],[],[],[],[],[],0,[],N([],:),[],"PARTIAL CANDIDATE");
    end
end
end

function printInnerCandidate(fid,k,ctx,motif,T,s,f,memS,memF,dagS,dagF,c,cid,n,N,output,status)
step2Section(fid,sprintf('CANDIDATE %d | %s',k,status));
r=ctx.reportContext;
r.signalIndices=[motif.I motif.S motif.F motif.SFeed motif.FFeed];
r.signalLabels=["I","m_Sd","m_Fd","m_S_feed","m_F_feed"];
r.signalIndices=[r.signalIndices motif.SOuter motif.FOuter];
r.signalLabels=[r.signalLabels "m_Sd_cyt" "m_Fd_cyt"];
for trace={motif.sTrace,motif.fTrace}
    tr=trace{1};
    if numel(tr)>1
        arm="S";if tr(end)==motif.FFeed,arm="F";end
        r.signalIndices=[r.signalIndices tr(1:end-1)];
        r.signalLabels=[r.signalLabels "m_"+arm+"_cargo" ...
            numberedLabels("m_"+arm+"_adapter_",numel(tr)-2)];
    end
end
if ~isempty(s)
    r.signalIndices=[r.signalIndices memS.outer];
    r.signalLabels=[r.signalLabels "m_in_S_cyt"];
    if s.directInlet
        r.signalIndices=[r.signalIndices s.input];r.signalLabels=[r.signalLabels "m_in_S"];
    else
        [ix,sl,sr]=labelConversions(s.trace,"m_in_S","m_S","r_S");
        r.signalIndices=[r.signalIndices ix];r.signalLabels=[r.signalLabels sl];
    end
    if ~isempty(s.path)
        products=sinkSignalProducts(s.path(end),ctx);
        labels="m_Sr";
        if numel(products)>1,labels=numberedLabels("m_Sr_",numel(products));end
        if ~isempty(products)
            r.signalIndices=[r.signalIndices products(:)'];r.signalLabels=[r.signalLabels labels];
        end
    end
end
if ~isempty(f)
    r.signalIndices=[r.signalIndices memF.outer];
    r.signalLabels=[r.signalLabels "m_in_F_cyt"];
    if f.directInlet
        r.signalIndices=[r.signalIndices f.input];r.signalLabels=[r.signalLabels "m_in_F"];
    else
        [ix,fl,fr]=labelConversions(f.trace,"m_in_F","m_F","r_F");
        r.signalIndices=[r.signalIndices ix];r.signalLabels=[r.signalLabels fl];
    end
end
if ~isempty(dagS)
    mid=dagS.trace(2:end-1);r.signalIndices=[r.signalIndices dagS.start mid];
    r.signalLabels=[r.signalLabels "DAG" numberedLabels("m_B0S_",numel(mid))];
end
if ~isempty(dagF)
    if isempty(dagS)
        r.signalIndices=[r.signalIndices dagF.start];r.signalLabels=[r.signalLabels "DAG"];
    end
    mid=dagF.trace(2:end-1);r.signalIndices=[r.signalIndices mid];
    r.signalLabels=[r.signalLabels numberedLabels("m_B0F_",numel(mid))];
end
if ~isempty(n)
    tr=poolIndex(ctx.ids,split(string(N.MetabolitePath)," -> "));
    [ix,nl,nr]=labelConversions(tr(:)',"m_Nin_1","m_N","r_N");
    r.signalIndices=[r.signalIndices ix tr(1) tr(end)];
    r.signalLabels=[r.signalLabels nl "m_c" "m_out"];
    r=addCounterRemovalProducts(r,c,ctx);
    r=addNeuronRemovalProducts(r,n,ctx);
end
if ~isempty(output)
    mid=output.trace(2:end-1);
    labels=numberedLabels("m_GSHmid_",numel(mid));
    if isfield(output,'transport')
        cargo=output.transport;
        cargoLabel="m_GSH_cargo";
        if ctx.ids(cargo.inner)=="gly[in]",cargoLabel="m_Gly";end
        labels(mid==cargo.inner)=cargoLabel+"_in";
        labels(mid==cargo.outer)=cargoLabel+"_cyt";
    end
    r.signalIndices=[r.signalIndices mid output.target];
    r.signalLabels=[r.signalLabels labels "m_GSH"];
end
report(fid,'SIGNAL METABOLITE MAP');
for label=reshape(unique(r.signalLabels,'stable'),1,[])
    i=r.signalIndices(find(r.signalLabels==label,1));
    step2Signal(fid,label,i,r.model);
end
step2Section(fid,'BLOCK 0S: DAG TO m_in_S');
if isempty(dagS)
    report(fid,'  No DAG-to-S connector is assigned to this candidate.');
else
    printInterfaceBlock(fid,dagS,"r_DAG_S",ctx,r,false);
    step2PrintReaction(fid,'r_T_in_S',memS.rx,memS.direction,r);
end
step2Section(fid,'BLOCK 0F: DAG TO m_in_F');
if isempty(dagF)
    report(fid,'  No DAG-to-F connector is assigned to this candidate.');
else
    printInterfaceBlock(fid,dagF,"r_DAG_F",ctx,r,false);
    step2PrintReaction(fid,'r_T_in_F',memF.rx,memF.direction,r);
end
step2Section(fid,'FAST AND SLOW BRANCHES');
if ~isempty(s)
    if s.directInlet
        report(fid,'  The S inlet supplies m_Sd directly.');
        if isempty(s.path)
            report(fid,'  No independent S sink is assigned to this candidate.');
        else
            report(fid,'  An independent chemical sink consumes m_Sd in parallel with the S antiport.');
            printReportPath(fid,s.path,"r_Sr",ctx,r);
        end
    else
        report(fid,sprintf('  Enclosed S arm | %d reactions including its sink.',numel(s.path)));
        printReportPath(fid,s.path,sr,ctx,r);
    end
end
if ~isempty(f)
    if f.directInlet
        report(fid,'  F is supplied directly to m_Fd by the inlet. No enclosed F delay arm is assigned.');
    else
        report(fid,sprintf('  Enclosed F arm | %d reactions including its sink.',numel(f.path)));
        printReportPath(fid,f.path,fr,ctx,r);
    end
end
step2Section(fid,'ANDERSON CANCELLER: INNER TRANSPORT AND CORE');
for j=1:height(T)
    step2PrintReaction(fid,T.Role(j),T.Index(j),T.Direction(j),r);
    if isfinite(T.CoreFluxMultiplier(j)),report(fid,sprintf('  Flux multiplier per normalized turnover: %.9g',T.CoreFluxMultiplier(j)));end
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
elseif isfield(output,'transport')
    printMembraneConnector(fid,output,ctx,r);
else
    printInterfaceBlock(fid,output,"r_GSH",ctx,r,true);
end
end

function r=addCounterRemovalProducts(r,c,ctx)
products=sinkSignalProducts(c.path(2),ctx);
labels="m_cr";
if numel(products)>1,labels=numberedLabels("m_cr_",numel(products));end
if ~isempty(products)
    r.signalIndices=[r.signalIndices products(:)'];
    r.signalLabels=[r.signalLabels labels];
end
end

function r=addNeuronRemovalProducts(r,n,ctx)
products=sinkSignalProducts(n.path(end),ctx);
r.signalIndices=[r.signalIndices products(:)'];
for j=1:numel(products)
    r.signalLabels(end+1)="m_Nr_"+string(j);
end
end

function printMembraneConnector(fid,output,ctx,r)
report(fid,['  Connector trace: ' char(joinText(ctx.ids(output.trace),' -> '))]);
report(fid,['  Connector net equation: ' char(step2NamedSide(max(-output.net,0),r)+" -> "+step2NamedSide(max(output.net,0),r))]);
if ~isempty(output.seed)
    report(fid,['  Initial recycled pools: ' char(joinText(ctx.ids(output.seed),'; '))]);
end
roles=outputReactionRoles(numel(output.rx));
for j=1:numel(roles)
    report(fid,sprintf('  %s flux multiplier per neuron-output molecule entering the connector: %.9g', ...
        roles(j),full(output.flux(j))));
    step2PrintReaction(fid,roles(j),output.rx(j),output.directions(j),r);
end
end


function printCounterSummary(fid,C,N)
step2Section(fid,'FORWARD COUNTERS AND NEURON SEARCH');
report(fid,sprintf('Counter candidates with a distinct r_cr: %d. Compatible neurons: %d.',height(C),height(N)));
for k=1:height(C)
    report(fid,sprintf('  Counter %d | m_c=%s | r_c: %s | r_cr: %s | neurons: %d.', ...
        C.CounterID(k),C.C_ID(k),C.FormationReactionID(k),C.LeakReactionID(k), ...
        nnz(N.CounterID==C.CounterID(k))));
end
end

function printCounterNeuronPath(fid,c,n,cid,N,neuronLabels,ctx,r)
report(fid,sprintf('  Forward counter %d and neuron %d. Counter drain mode: %s.',cid,N.NeuronID,N.DrainMode));
printReportPath(fid,c.path,["r_c","r_cr"],ctx,r);
report(fid,sprintf('  r_cr and %s consume m_c in parallel as separate reactions.',neuronLabels(1)));
if n.outputID>0
    report(fid,'  r_Nr consumes m_Nd_1 in parallel with r_GSH_1. Their rates determine the split.');
    if ~isempty(n.seed)
        report(fid,['  Initial recycled metabolite pools: ' char(joinText(ctx.ids(n.seed),'; '))]);
    end
    report(fid,['  Neuron conversion flux multipliers per m_c molecule entering the neuron: ' char(fluxText(n.flux,'; '))]);
end
printReportPath(fid,n.path,neuronLabels,ctx,r);
end



function [rails,scan,audit,depthTable,sinks]=findBranchRails(target,motif,ctx,cfg,role,armLength)
rails=struct('id',{},'input',{},'trace',{},'signal',{},'path',{},'parts',{},'directInlet',{});
scan=searchCount(role+"_branch_rail");
delta=ctx.B(target,:)-ctx.A(target,:);
terminal=setdiff(find(abs(delta)>1e-8),ctx.counterDrainOnly);
auditRows=cell(0,9);passes=[];sinks=[];
for o=reshape(terminal,1,[])
    overlap=setdiff(intersect(ctx.parts{o},motif.parts),target);
    kind="terminal_producer";primitive=ismember(target,ctx.oneOut{o});
    if delta(o)<0
        kind="independent_sink";primitive=ismember(target,ctx.oneIn{o});
    end
    status="eligible";
    if ~ctx.known(o),status="gross_unknown";
    elseif ~ctx.branchAllows(o),status="branch_amp_excluded";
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
            if ~ctx.known(o)||~ctx.hasEC(o)||~isolated(o,motif.rx,motif.parts,allowed,ctx) ...
                    ||~isolated(o,ctx.rx(state.path),state.parts,node,ctx),continue;end
            path=[o state.path];
            if ~controlsOK(ctx.rx(path),ctx),continue;end
            parts=union(ctx.parts{o},state.parts);
            for input=reshape(setdiff(ctx.oneIn{o},state.trace,'stable'),1,[])
                trace=[input state.trace];
                if d+1==armLength
                    if kept<cfg.maxBranchRailsPerDepth
                        rails(end+1)=struct('id',numel(rails)+1,'input',input,'trace',trace,'signal',target, ...
                            'path',path,'parts',parts,'directInlet',false); %#ok<AGROW>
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
rows=cell(0,14);
for role=["S","F"]
    rails=slow;if role=="F",rails=fast;end
    for k=1:numel(rails)
        r=rails(k);sink="";products="";
        if ~isempty(r.path)
            sink=rxText(r.path(end),ctx);
            products=joinText(ctx.ids(sinkSignalProducts(r.path(end),ctx)),';');
        end
        rows(end+1,:)={role,r.id,ctx.ids(r.input),ctx.ids(r.signal),max(0,numel(r.path)-1),numel(r.path), ...
            joinText(ctx.ids(r.trace),' -> '),rxText(r.path,ctx),dirText(r.path,ctx), ...
            eqText(r.path,ctx),sink,all(ctx.known(r.path)),r.directInlet,products}; %#ok<AGROW>
    end
end
T=cellTable(rows,{'Arm','RailID','InputID','SignalID','ConversionCount','TotalReactionsWithSink', ...
    'MetabolitePath','ReactionIDs','Directions','Equations','SinkReactionID','GrossKnown','DirectSignalInlet','SinkProductIDs'}, ...
    {'string','double','string','string','double','double','string','string','string','string','string','logical','logical','string'});
end

function products=sinkSignalProducts(o,ctx)
% Label noncurrency net products. Leave a redox pair's product unlabeled
% when its partner is consumed in the same reaction. Both still appear in
% the full equation and count in metabolite overlap checks.
net=ctx.B(:,o)-ctx.A(:,o);
products=find(net>1e-8&~ctx.currency);
pairs=["q10" "q10h2";"fad" "fadh2";"nad" "nadh";"nadp" "nadph"];
met=erase(ctx.ids,"[in]");
for k=1:size(pairs,1)
    if any(net<-1e-8&met==pairs(k,1))
        products=products(met(products)~=pairs(k,2));
    elseif any(net<-1e-8&met==pairs(k,2))
        products=products(met(products)~=pairs(k,1));
    end
end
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
        rx=[branch.rx(:);downstreamRx;neuron.outputRx(:)];
        if neuron.outputID>0,rx=ctx.model.nativeID(rx);end
        enzymeRx=[branch.controlledRx(:);downstreamRx];
        if neuron.outputID>0,enzymeRx=[enzymeRx;neuron.connector.enclosedRx(:)];end
        overlap=setdiff(intersect(branch.parts,union(c.parts,neuron.parts)),neuron.buffered);
        if numel(unique(rx))~=numel(rx)||~isempty(overlap) ...
                ||~controlsOK(enzymeRx,ctx),continue;end
        rows(end+1,:)={size(rows,1)+1,b,neuron.counter,n,ctx.ids(c.output)}; %#ok<AGROW>
    end
    if scan.LimitReached,break;end
end
scan.Kept=size(rows,1);
T=cellTable(rows,{'DesignID','BranchPairID','CounterID','NeuronID','CounterOutputID'}, ...
    {'double','double','double','double','string'});
end



function [counters,C,neurons,N,formationAudit,coverage,entryAudit,scan]=findCounterNeuronPairs(motif,ctx,cfg,plans)
membraneMode=nargin==4;
counters=struct('output',{},'path',{},'parts',{},'mode',{});
neurons=struct('counter',{},'path',{},'parts',{},'outputID',{},'outputRx',{},'seed',{},'flux',{}, ...
    'buffered',{},'connector',{});
counterRows=cell(0,16);neuronRows=cell(0,20);
formationRows=cell(0,8);coverageRows=cell(0,13);entryRows=cell(0,10);
scan=searchCount("counter");leakTests=0;independentKept=0;
counterPort=poolIndex(ctx.ids,cfg.counterOutputPoolID);
entryProduct=poolIndex(ctx.ids,cfg.neuronEntryProductPoolID);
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
    if status=="eligible_single_I_formation"&&~ismember(counterPort,products)
        status="does_not_produce_configured_m_c";
    end
    if status=="eligible_single_I_formation"
        c=counterPort;
        formation=struct('output',c,'path',o,'parts',ctx.parts{o},'mode',"IndependentDrain");
        entryMotif=motif;
        if membraneMode,entryMotif.parts=setdiff(entryMotif.parts,ctx.neuronBufferedPools);end
        [entries,baseAudit]=neuronEntries(formation,entryMotif,ctx,cfg.neuronEntryReactionID,entryProduct);
        if isempty(entries)
            status="configured_r_Nf_unavailable";
            [paths,sc]=scanPaths(entries,formation);
            recordCandidate(formation,paths,sc,baseAudit,false);
        else
            leaks=ctx.from{c};
            curated=ctx.counterDrainOnly;
            if ~isempty(curated)&&ismember(c,ctx.oneIn{curated}),leaks=[leaks curated];end
            leakIDs=ctx.model.nativeID(ctx.rx(leaks));
            leaks=leaks(ctx.known(leaks)&leakIDs~=cfg.neuronEntryReactionID);
            for leak=reshape(leaks,1,[])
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
                [paths,sc]=scanPaths(starts,candidate);
                recordCandidate(candidate,paths,sc,entryCheck,~isempty(starts));
                independentKept=independentKept+~isempty(starts);
            end
            if independentKept==oldIndependent&&~scan.LimitReached
                status="no_separate_r_cr_compatible_with_r_Nf";
            end
        end
    end
    formationRows(end+1,:)={rxText(o,ctx),ctx.direction(o),eqText(o,ctx), ...
        joinText(ctx.ids(shared),';'),joinText(ctx.ids(products),';'),independentKept-oldIndependent, ...
        status,0}; %#ok<AGROW>
    if scan.LimitReached,break;end
end
scan.Kept=numel(counters);
scan.Tests=scan.Tests+leakTests;
C=cellTable(counterRows,{'CounterID','I_ID','C_ID','FormationReactionID','FormationDirection', ...
    'FormationEquation','FormationPrimitiveScale','C_GainPerPrimitiveEvent', ...
    'LeakReactionID','LeakDirection','LeakEquation','HasIndependentLeak','DrainMode', ...
    'LeakRole','LeakProductIDs','LeakSource'}, ...
    {'double','string','string','string','double','string','double','double', ...
    'string','double','string','logical','string','string','string','string'});
N=cellTable(neuronRows,{'NeuronID','CounterID','InputC_ID','NeuronOutputID','ConversionCount', ...
    'ConversionReactionIDs','ConversionDirections','MetabolitePath','ConversionEquations', ...
    'OutputRemovalReactionID','OutputRemovalDirection','OutputRemovalEquation', ...
    'DrainMode','CounterDrainReactionID','MembraneOutputPlanID','InitialRecycledPools','NeuronFluxMultipliers', ...
    'ConversionRoles','OutputRemovalRole','OutputRemovalProductIDs'}, ...
    {'double','double','string','string','double','string','string','string','string','string','double','string', ...
    'string','string','double','string','string','string','string','string'});
formationAudit=cellTable(formationRows,{'ReactionID','Direction','Equation','SharedOutsideI','Products', ...
    'CounterCandidates','Status','NeuronEntryDrainCounterCandidates'}, ...
    {'string','double','string','string','string','double','string','double'});
coverage=cellTable(coverageRows,{'CounterID','InputC_ID','PathStates','NeuronCandidates', ...
    'StateLimitReached','CandidateLimitReached','DrainMode','FormationReactionID', ...
    'IndependentDrainReactionID','EligibleFirstTransitions','BalanceSolverUnresolved', ...
    'ConnectorValidationTests','OutputRemovalTests'}, ...
    {'double','string','double','double','logical','logical','string','string','string','double','double','double','double'});
entryAudit=cellTable(entryRows,{'CounterID','InputC_ID','DrainMode','FormationReactionID', ...
    'IndependentDrainReactionID','EntryReactionID','EntryEquation','ForwardProducts', ...
    'OtherSharedMetabolites','Status'}, ...
    {'double','string','string','string','string','string','string','string','string','string'});

    function [found,counts]=scanPaths(entries,candidate)
        if isempty(entries)
            found=[];
            counts=struct('states',0,'stateLimit',false,'candidateLimit',false, ...
                'entries',0,'unresolved',0,'connectorTests',0,'removalTests',0);
        elseif membraneMode
            [found,counts]=scanMembraneNeuron(entries,candidate,motif,ctx,cfg,plans);
        else
            [found,counts]=scanNeuron(entries,candidate,motif,ctx,cfg);
            counts.unresolved=0;counts.connectorTests=0;counts.removalTests=0;
        end
    end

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
            drain=option.path(2);
            drainProducts=sinkSignalProducts(drain,ctx);
            drainSource="Puniya model";
            if ismember(drain,ctx.counterDrainOnly),drainSource="Rhea:35847 / UniProt:Q9NYA1";end
            counterRows(end+1,:)={cid,ctx.ids(motif.I),ctx.ids(port),rxText(form,ctx), ...
                ctx.direction(form),eqText(form,ctx),ctx.scale(form),full(ctx.B(port,form))*ctx.scale(form), ...
                drainID,drainDirection,drainEq,independent,option.mode,"r_cr", ...
                joinText(ctx.ids(drainProducts),';'),drainSource};
        end
        coverageRows(end+1,:)={cid,ctx.ids(port),counts.states,numel(found), ...
            counts.stateLimit,counts.candidateLimit,option.mode,rxText(form,ctx),drainID,counts.entries,counts.unresolved, ...
            counts.connectorTests,counts.removalTests};
        for j=1:size(firstAudit,1)
            entryRows(end+1,:)=[{cid,ctx.ids(port),option.mode,rxText(form,ctx),drainID},firstAudit(j,:)];
        end
        for j=1:numel(found)
            rail=found(j);reactionPath=[rail.path rail.sink];
            planID=0;outputRx=[];seed=[];flux=[];buffered=[];connector=[];
            parts=union(rail.parts,ctx.parts{rail.sink});
            if membraneMode
                planID=rail.outputID;seed=rail.seed;flux=rail.flux;buffered=ctx.neuronBufferedPools;
                connector=rail.connector;outputRx=connector.rx;
                parts=union(parts,connector.parts);
            end
            sinkID=rxText(rail.sink,ctx);sinkDir=ctx.direction(rail.sink);sinkEq=eqText(rail.sink,ctx);
            neurons(end+1)=struct('counter',cid,'path',reactionPath,'parts',parts, ...
                'outputID',planID,'outputRx',outputRx,'seed',seed,'flux',flux,'buffered',buffered, ...
                'connector',connector);
            [~,~,roles]=labelConversions(rail.trace,"m_Nin_1","m_N","r_N");
            removalProducts=sinkSignalProducts(rail.sink,ctx);
            neuronRows(end+1,:)={numel(neurons),cid,ctx.ids(port),ctx.ids(rail.trace(end)),numel(rail.path), ...
                rxText(rail.path,ctx),dirText(rail.path,ctx),joinText(ctx.ids(rail.trace),' -> '), ...
                eqText(rail.path,ctx),sinkID,sinkDir,sinkEq,option.mode,drainID,planID, ...
                joinText(ctx.ids(seed),';'),fluxText(flux,';'), ...
                joinText(roles(1:end-1),';'),roles(end),joinText(ctx.ids(removalProducts),';')};
        end
    end
end


function [entries,audit]=neuronEntries(formation,motif,ctx,entryReactionID,entryProduct)
port=formation.output;
pool=union(motif.parts,formation.parts);
used=[motif.rx;ctx.rx(formation.path(:))];
entries=struct('path',{},'trace',{},'parts',{},'auditRow',{});
audit=cell(0,5);
for o=reshape(find(ctx.A(port,:)-ctx.B(port,:)>1e-8),1,[])
    shared=setdiff(intersect(ctx.parts{o},pool),port);
    products=setdiff(ctx.oneOut{o},port);
    status="eligible_entry";
    if ctx.model.nativeID(ctx.rx(o))~=entryReactionID,status="different_from_configured_r_Nf";
    elseif ~ctx.known(o),status="gross_unknown";
    elseif ismember(ctx.rx(o),used),status="reaction_reused";
    elseif ~isempty(shared),status="additional_metabolite_overlap";
    elseif ~ctx.hasEC(o),status="EC_unresolved";
    elseif ~ismember(port,ctx.oneIn{o}),status="not_single_C_consumption";
    elseif ~ismember(entryProduct,products),status="does_not_produce_configured_m_Nf";
    elseif ~controlsOK(ctx.rx([formation.path o]),ctx),status="EC_or_gene_conflict";
    else
        entries(end+1)=struct('path',o,'trace',[port entryProduct], ...
            'parts',ctx.parts{o},'auditRow',size(audit,1)+1); %#ok<AGROW>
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
    if ctx.model.nativeID(ctx.rx(o))==ctx.model.nativeID(ctx.rx(leak))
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



function s = fluxText(values,delimiter)
% MATLAB compose requires a full numeric array.
s=joinText(compose('%.9g',full(values(:))),delimiter);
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
rows=cell(0,6);capped=false;tests=0;
for d=1:height(designs)
    br=branches(designs.BranchPairID(d));n=designs.NeuronID(d);
    out=links.OutputRouteID(links.NeuronID==N.NeuronID(n));
    for j=reshape(out,1,[])
        if tests>=cfg.maxInterfaceJoinTests||size(rows,1)>=cfg.maxDesigns
            capped=true;break;
        end
        tests=tests+1;
        if ~outputFitsBranch(output(j),br,ctx),continue;end
        rows(end+1,:)={size(rows,1)+1,designs.DesignID(d),br.dagRouteS,br.dagRouteF,j,br.delayArmsAssigned}; %#ok<AGROW>
    end
    if capped,break;end
end
T=cellTable(rows,{'ConnectionID','Stage7DesignID','DAGRouteS_ID','DAGRouteF_ID', ...
    'OutputRouteID','DelayArmsAssigned'}, ...
    {'double','double','double','double','double','logical'});
end



function fits=outputFitsBranch(output,branch,ctx)
rx=ctx.rx(output.path(:));branchRx=branch.rx;buffered=[];
if isfield(output,'transport')
    rx=ctx.model.nativeID(output.rx);
    branchRx=ctx.model.nativeID(branchRx);
    buffered=ctx.neuronBufferedPools;
end
fits=~any(ismember(rx,branchRx))&&isempty(setdiff(intersect(output.parts,branch.parts),buffered));
end

function [trace,signals,roles]=labelConversions(trace,input,prefixM,prefixR)
% Preserve endpoint/sink roles and number only the extra internal steps.
n=numel(trace)-1;
if prefixM=="m_N"&&n==1
    signals=[input "m_Nd_1"];
    roles=["r_Nd" "r_Nr"];
elseif prefixM=="m_N"
    signals=[input "m_Nf_1" numberedLabels("m_Nmid_1_",n-2) "m_Nd_1"];
    roles=["r_Nf" numberedLabels("r_Nmid_1_",n-2) "r_Nd" "r_Nr"];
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
    report(fid,sprintf('  %s module flux multiplier: %.9g',role,full(path.flux(j))));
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
if model.nativeID(j)=="SPHK1_COUNTER_CURATED"
    ec="2.7.1.91";source="Curated human SPHK1 (UniProt Q9NYA1)";
    reference="https://www.rhea-db.org/rhea/35847";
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
domain(ctx.counterDrainOnly)=false;
for o=reshape(find(ctx.known&domain),1,[])
    net=ctx.B(:,o)-ctx.A(:,o);
    from=find(net<-1e-8&~ctx.currency);to=find(net>1e-8&~ctx.currency);
    [u,v]=ndgrid(from,to);
    rows{o}=[u(:) v(:) repmat(o,numel(u),1)];
end
edges=vertcat(rows{:});
if isempty(edges),edges=zeros(0,3);end
G=struct('edges',edges,'from',{cell(numel(ctx.ids),1)},'to',{cell(numel(ctx.ids),1)});
for k=1:size(edges,1)
    u=edges(k,1);v=edges(k,2);
    G.from{u}(end+1)=k;G.to{v}(end+1)=k;
end
end




function [routes,links,audit]=searchArmConnectors(source,otherSignals,rails,mem,motif,G,ctx,cfg,supplyPorts)
routes=emptyInterfaceRoutes();linkRows=cell(0,10);auditRows=cell(0,13);
cache=containers.Map('KeyType','char','ValueType','any');
routeID=containers.Map('KeyType','char','ValueType','double');
domain=false(numel(ctx.rx),1);domain(G.edges(:,3))=true;
if isempty(rails)
    auditRows(1,:)={0,ctx.ids(source),"","","",0,Inf,0,0,0,false,"no_eligible_arm",false};
end
motifNative=ctx.model.nativeID(motif.rx);
allNative=ctx.model.nativeID(ctx.rx);
for k=1:numel(rails)
    r=rails(k);armRx=ctx.rx(r.path(:));direct=r.directInlet;
    if direct
        ports=reshape(supplyPorts,1,[]);
    else
        ports=reshape(find([mem.inner]==r.input),1,[]);
    end
    used=ctx.model.nativeID(armRx);
    keptPort=false;
    for port=ports
        t=mem(port);target=t.outer;
        memID=ctx.model.nativeID(t.rx);memDirection=t.direction;
        shared=[];sharedInlet=[];
        if direct
            % A direct signal inlet joins the compartment copies already
            % in the output antiport. Only these two pools may be shared.
            shared=target;sharedInlet=[target r.input];
        end
        if ismember(memID,[motifNative(:);used(:)]) ...
                ||~isempty(intersect(t.parts,otherSignals)) ...
                ||~isempty(setdiff(intersect(t.parts,motif.parts),sharedInlet)) ...
                ||~isempty(setdiff(intersect(t.parts,r.parts),r.input)),continue;end
        keptPort=true;
        parts=union(r.parts,t.parts);
        blocked=union(otherSignals,setdiff(parts,target));
        allowed=domain&interfaceMask(source,target,shared,ctx,motif) ...
            &~ismember(allNative,[motifNative(:);used(:);memID]) ...
            &~full(any(ctx.A(blocked,:)+ctx.B(blocked,:)>1e-8,1))';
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
                numel(a.path),memID,memDirection,direct,~isempty(r.path)}; %#ok<AGROW>
        end
        auditRows(end+1,:)={r.id,ctx.ids(source),ctx.ids(r.input),ctx.ids(target),memID,memDirection, ...
            sc.distance,sc.tests,sc.unresolved,numel(found),sc.capped,status,direct}; %#ok<AGROW>
    end
    if ~keptPort
        auditRows(end+1,:)={r.id,ctx.ids(source),ctx.ids(r.input),"","",0,Inf,0,0,0,false, ...
            "no_isolated_input_membrane",direct}; %#ok<AGROW>
    end
end
links=cellTable(linkRows,{'RailID','RouteID','MembraneIndex','CytosolicTarget','ArmInput', ...
    'ConnectorSteps','MembraneReactionID','MembraneDirection','DirectSignalInlet','SinkAssigned'}, ...
    {'double','double','double','string','string','double','string','double','logical','logical'});
[~,order]=sortrows([double(links.DirectSignalInlet),-double(links.SinkAssigned), ...
    links.ConnectorSteps,links.RailID,links.RouteID,links.MembraneIndex]);
links=links(order,:);
audit=cellTable(auditRows,{'RailID','SourceID','ArmInput','CytosolicTarget','MembraneReactionID', ...
    'MembraneDirection','GraphDistance','BalanceTests','SolverUnresolved','RoutesRetained', ...
    'SearchCapReached','Status','DirectSignalInlet'}, ...
    {'double','string','string','string','string','double','double','double','double','double','logical','string','logical'});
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

function [plans,coverage]=searchMembraneOutputs(exports,ctx,G,motif,cfg)
% Search outward from every native, model-permitted export orientation.
% The cytosolic receiver must end in de novo GSH synthesis.
plans=struct('start',{},'target',{},'path',{},'trace',{},'parts',{},'flux',{},'net',{}, ...
    'overlap',{},'transport',{});
rows=cell(0,10);
gsh=poolIndex(ctx.ids,"gthrd[cyt]");
gssg=poolIndex(ctx.ids,"gthox[cyt]");
cyt=endsWith(ctx.ids,"[cyt]");
domain=~full(any(ctx.A(~cyt,:)+ctx.B(~cyt,:)>1e-8,1))';
terminal=ctx.model.nativeID(ctx.rx)=="GTHS"&full(ctx.B(gsh,:)>1e-8)';
assert(any(domain&terminal&ctx.known),'Anderson:Glutathione','Cytosolic GTHS is missing.');
policy=domain&(full(ctx.B(gsh,:)<=1e-8)'|terminal) ...
    &full(all(ctx.A([gsh gssg],:)<=1e-8,1))'&full(ctx.B(gssg,:)<=1e-8)';
motifIDs=ctx.model.nativeID(motif.rx);
native=ctx.model.nativeID(ctx.rx);
allowedBase=policy&ctx.known&~ismember(native,motifIDs) ...
    &~full(any(ctx.A(motif.parts,:)+ctx.B(motif.parts,:)>1e-8,1))';
distance=reverseDistances(gsh,allowedBase,G);
cfg.maxSteps=cfg.maxReceiverSteps;
cfg.maxRoutesPerEndpoint=cfg.maxReceiverRoutesPerExport;
if ~isempty(exports)
    [~,order]=sort(distance([exports.outer]));
else
    order=[];
end
for j=reshape(order,1,[])
    t=exports(j);tid=ctx.model.nativeID(t.rx);
    status="no_graph_path";tests=0;unresolved=0;kept=0;capped=false;
    if ismember(tid,motifIDs)||~isempty(intersect(t.parts,motif.parts))
        status="overlap_with_canceller";
    elseif distance(t.outer)<=cfg.maxSteps&&t.outer~=gsh
        if numel(plans)>=cfg.maxOutputPlans
            status="plan_limit";capped=true;
        else
            blocked=setdiff(t.parts,t.outer);
            allowed=allowedBase&native~=tid&full(ctx.B(t.outer,:)<=1e-8)' ...
                &~full(any(ctx.A(blocked,:)+ctx.B(blocked,:)>1e-8,1))';
            runCfg=cfg;
            runCfg.maxRoutesPerEndpoint=min(runCfg.maxRoutesPerEndpoint,cfg.maxOutputPlans-numel(plans));
            [routes,sc]=findInputRoutesByDepth(t.outer,gsh,allowed,ctx,motif,G,runCfg);
            tests=sc.tests;unresolved=sc.unresolved;capped=sc.capped;
            for k=1:numel(routes)
                r=routes(k);
                r.parts=union(r.parts,t.parts);
                r.transport=t;
                plans(end+1)=r; %#ok<AGROW>
                kept=kept+1;
            end
            status="no_balanced_receiver";
            if kept>0,status="receiver_retained";end
        end
    elseif isfinite(distance(t.outer))
        status="outside_receiver_step_limit";
    end
    rows(end+1,:)={ctx.ids(t.inner),ctx.ids(t.outer),tid,t.direction, ...
        distance(t.outer),tests,unresolved,kept,capped,status}; %#ok<AGROW>
end
coverage=cellTable(rows,{'EnclosedExportCargoID','CytosolicCargoID','TransportReactionID','TransportDirection', ...
    'ReceiverGraphLowerBound','BalanceTests','SolverUnresolved','ReceiverPlans','SearchCapReached','Status'}, ...
    {'string','string','string','double','double','double','double','double','logical','string'});
end

function [paths,sc]=scanMembraneNeuron(entries,counter,motif,ctx,cfg,plans)
% Reverse distances prune the search toward a usable transport endpoint.
% Keep the ordinary EC and gene checks. Shared buffered pools are scoped
% to the neuron. Other repeated substrates must actually balance.
paths=struct('path',{},'trace',{},'parts',{},'sink',{},'outputID',{},'seed',{},'flux',{},'connector',{});
sc=struct('states',0,'stateLimit',false,'candidateLimit',false,'entries',numel(entries),'unresolved',0, ...
    'removalTests',0,'connectorTests',0);
nd=poolIndex(ctx.ids,cfg.neuronOutputPoolID);
bySignal=cell(numel(ctx.ids),1);
mask=setdiff(union(motif.parts,counter.parts),ctx.neuronBufferedPools);
used=ctx.model.nativeID([motif.rx(:);ctx.rx(counter.path(:))]);
for j=1:numel(plans)
    p=plans(j);
    ids=ctx.model.nativeID([p.transport.rx;ctx.rx(p.path(:))]);
    if p.transport.inner~=nd&&~ismember(nd,p.parts) ...
            &&isempty(intersect(p.parts,mask))&&~any(ismember(ids,used))
        bySignal{p.transport.inner}(end+1)=j;
    end
end
if all(cellfun(@isempty,bySignal)),return;end
domain=endsWith(ctx.ids,"[in]");
allowed=ctx.known&ctx.hasEC&~full(any(ctx.A(~domain,:)+ctx.B(~domain,:)>1e-8,1))' ...
    &~ismember(ctx.model.nativeID(ctx.rx),used) ...
    &~full(any(ctx.A(mask,:)+ctx.B(mask,:)>1e-8,1))';
removals=ctx.from{nd};removals=removals(allowed(removals));
if isempty(removals),return;end
exportDistance=transportNeuronDistances(find(~cellfun(@isempty,bySignal)),allowed,ctx);
if exportDistance(nd)+cfg.neuronMinDepth>cfg.neuronMaxDepth,return;end
toOutput=transportNeuronDistances(nd,allowed,ctx)+exportDistance(nd);
keep=arrayfun(@(e)toOutput(e.trace(end))<=cfg.neuronMaxDepth-1,entries);
queue=entries(keep);
if numel(queue)>cfg.maxTransportNeuronStates
    queue=queue(1:cfg.maxTransportNeuronStates);sc.stateLimit=true;
end
head=1;
while head<=numel(queue)
    state=queue(head);head=head+1;sc.states=sc.states+1;
    node=state.trace(end);depth=numel(state.path);
    native=ctx.model.nativeID(ctx.rx(state.path));
    split=find(state.trace==nd,1);
    if ~isempty(split)&&split-1>=cfg.neuronMinDepth&&split<=depth&&~isempty(bySignal{node})
        [paths,sc]=matchMembraneNeuron(paths,sc,state,split,counter,motif,ctx,cfg,plans,bySignal{node},removals);
        if sc.candidateLimit,return;end
    end
    if depth>=cfg.neuronMaxDepth||(~isempty(split)&&split-1<cfg.neuronMinDepth),continue;end
    distance=toOutput;
    if ~isempty(split),distance=exportDistance;end
    for o=reshape(ctx.from{node},1,[])
        if ~allowed(o)||ismember(ctx.model.nativeID(ctx.rx(o)),native),continue;end
        next=setdiff(ctx.oneOut{o},state.trace,'stable');
        next=next(distance(next)<=cfg.neuronMaxDepth-depth-1);
        if isempty(next),continue;end
        shared=setdiff(intersect(ctx.parts{o},state.parts),[node;ctx.neuronBufferedPools(:)]);
        if ~isempty(shared)
            prior=ctx.B(shared,state.path)-ctx.A(shared,state.path);
            change=ctx.B(shared,o)-ctx.A(shared,o);
            if any(~((change>1e-8&any(prior<-1e-8,2))|(change<-1e-8&any(prior>1e-8,2)))),continue;end
        end
        if ~controlsOK(ctx.rx([counter.path(:);state.path(:);o]),ctx),continue;end
        for v=reshape(next,1,[])
            if numel(queue)>=cfg.maxTransportNeuronStates,sc.stateLimit=true;break;end
            queue(end+1)=struct('path',[state.path o],'trace',[state.trace v], ...
                'parts',union(state.parts,ctx.parts{o}),'auditRow',state.auditRow); %#ok<AGROW>
        end
    end
end
end

function [paths,sc]=matchMembraneNeuron(paths,sc,state,split,counter,motif,ctx,cfg,plans,planIDs,removals)
nd=state.trace(split);node=state.trace(end);
neuronPath=state.path(1:split-1);
tail=state.path(split:end);
neuronParts=unique(vertcat(ctx.parts{neuronPath}));
tailParts=unique(vertcat(ctx.parts{tail}));
if ~isempty(setdiff(intersect(neuronParts,tailParts),nd)),return;end
[flux,seed,solved]=balanceMembraneNeuron(counter.output,nd,neuronPath,ctx);
sc.unresolved=sc.unresolved+~solved;
if isempty(flux),return;end
[tailFlux,tailSeed,solved]=balanceMembraneNeuron(nd,node,tail,ctx);
sc.unresolved=sc.unresolved+~solved;
if isempty(tailFlux),return;end
controlled=[counter.path(:);state.path(:)];
pathIDs=ctx.model.nativeID(ctx.rx(state.path));
used=ctx.model.nativeID([motif.rx(:);ctx.rx(controlled)]);
parts=union(union(motif.parts,counter.parts),state.parts);
for j=reshape(planIDs,1,[])
    plan=plans(j);
    ids=ctx.model.nativeID([plan.transport.rx;ctx.rx(plan.path(:))]);
    if any(ismember(ids,pathIDs))||~isempty(setdiff(intersect(plan.parts,state.parts),node)),continue;end
    sc.connectorTests=sc.connectorTests+1;
    connector=buildMembraneConnector(nd,tail,state.trace(split:end),tailFlux,tailSeed,plan,ctx);
    if isempty(connector),continue;end
    connector.overlap=intersect(connector.parts,motif.parts);
    usedHere=[used;ids];
    blocked=setdiff(union(parts,plan.parts),nd);
    for sink=reshape(removals,1,[])
        sc.removalTests=sc.removalTests+1;
        if ismember(ctx.model.nativeID(ctx.rx(sink)),usedHere) ...
                ||~isempty(intersect(ctx.parts{sink},blocked)) ...
                ||~controlsOK(ctx.rx([controlled;sink]),ctx),continue;end
        if numel(paths)>=cfg.maxNeuronsPerCounter,sc.candidateLimit=true;return;end
        paths(end+1)=struct('path',neuronPath,'trace',state.trace(1:split), ...
            'parts',neuronParts,'sink',sink,'outputID',j,'seed',seed,'flux',flux, ...
            'connector',connector); %#ok<AGROW>
    end
end
end

function distance=transportNeuronDistances(targets,allowed,ctx)
queue=targets(:);
distance=inf(numel(ctx.ids),1);distance(queue)=0;head=1;
while head<=numel(queue)
    node=queue(head);head=head+1;
    for o=reshape(ctx.to{node},1,[])
        if ~allowed(o),continue;end
        upstream=ctx.oneIn{o};
        new=upstream(isinf(distance(upstream)));
        distance(new)=distance(node)+1;
        queue=[queue;new(:)]; %#ok<AGROW>
    end
end
end

function [flux,seed,solved]=balanceMembraneNeuron(start,target,path,ctx)
a=ctx.A(:,path);b=ctx.B(:,path);net=b-a;
internal=find(~ctx.currency&any(a>1e-8,2)&any(b>1e-8,2));
internal=setdiff(internal,[start;target;ctx.neuronBufferedPools(:)]);
[flux,solved]=positiveFlux(full([net(internal,:);net(start,:)]),[zeros(numel(internal),1);-1]);
seed=[];
if isempty(flux),return;end
total=net*flux;
if total(target)<=1e-8,flux=[];return;end
buffered=ctx.currency;buffered(ctx.neuronBufferedPools)=true;
feed=buffered|total<-1e-8;feed(start)=false;
available=feed;available(start)=true;
% Seed only balanced intermediates required before the path regenerates them.
for k=1:numel(path)
    missing=find(a(:,k)>1e-8&~available);
    if ~all(ismember(missing,internal)),flux=[];return;end
    seed=union(seed,missing);
    available(missing)=true;
    available(b(:,k)>1e-8)=true;
end
feed(seed)=true;
without=substrateClosure(feed,a,b);
feed(start)=true;
[with,fired]=substrateClosure(feed,a,b);
if without(target)||~with(target)||~all(fired),flux=[];end
end

function connector=buildMembraneConnector(start,tail,trace,flux,seed,plan,ctx)
connector=[];
t=plan.transport;
a=ctx.reportContext.R(:,t.rx);b=ctx.reportContext.P(:,t.rx);
if t.direction<0,[a,b]=deal(b,a);end
net=(ctx.B(:,tail)-ctx.A(:,tail))*flux;
insideRate=net(t.inner)/(a(t.inner)-b(t.inner));
outsideRate=insideRate*(b(t.outer)-a(t.outer));
A=[ctx.A(:,tail) a ctx.A(:,plan.path)];
B=[ctx.B(:,tail) b ctx.B(:,plan.path)];
% Rates indexed from sparse stoichiometry can be sparse scalars.
weights=full([flux(:);insideRate;plan.flux(:)*outsideRate]);
total=(B-A)*weights;
if any(weights<=0)||abs(total(start)+1)>1e-8||abs(total(t.inner))>1e-8 ...
        ||abs(total(t.outer))>1e-8||total(plan.target)<=1e-8,return;end
feed=ctx.currency|total<-1e-8;
feed([seed(:);ctx.neuronBufferedPools(:)])=true;feed(start)=false;
without=substrateClosure(feed,A,B);
feed(start)=true;
[with,fired]=substrateClosure(feed,A,B);
if without(plan.target)||~with(plan.target)||~all(fired),return;end
parts=union(unique(vertcat(ctx.parts{tail})),plan.parts);
connector=struct('start',start,'target',plan.target,'path',[tail plan.path], ...
    'trace',[trace plan.trace],'parts',parts,'flux',weights,'net',total,'seed',seed, ...
    'overlap',plan.overlap,'transport',t,'rx',[ctx.rx(tail(:));t.rx;ctx.rx(plan.path(:))], ...
    'directions',[ctx.direction(tail(:));t.direction;ctx.direction(plan.path(:))], ...
    'enclosedRx',ctx.rx(tail(:)));
end

function roles=outputReactionRoles(count)
roles="r_GSH_"+string(1:count);
end

function T=describeMembranePlans(plans,ctx)
rows=cell(numel(plans),9);
for j=1:numel(plans)
    p=plans(j);t=p.transport;
    rows(j,:)={j,ctx.ids(t.inner),ctx.ids(t.outer),ctx.model.nativeID(t.rx), ...
        t.direction,membraneEquation(t,ctx),rxText(p.path,ctx),ctx.ids(p.target), ...
        equation(max(-p.net,0),max(p.net,0),ctx.model)};
end
T=cellTable(rows,{'OutputPlanID','EnclosedExportCargoID','CytosolicCargoID','TransportReactionID', ...
    'TransportDirection','TransportEquation','ReceiverReactionIDs','GlutathioneID','ReceiverNetEquation'}, ...
    {'double','string','string','string','double','string','string','string','string'});
end

function [routes,T]=linkMembraneConnectors(neurons,ctx)
% Each accepted neuron has one validated connector and an independent sink.
routes=[neurons.connector];
rows=cell(numel(neurons),6);
for k=1:numel(neurons)
    n=neurons(k);p=routes(k);
    rows(k,:)={k,k,n.counter,ctx.ids(p.start),ctx.ids(p.target),numel(p.rx)};
end
T=cellTable(rows,{'OutputRouteID','NeuronID','CounterID','m_Nd','GlutathioneID','OutputReactionCount'}, ...
    {'double','double','double','string','string','double'});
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




function T=describeRoutes(routes,ctx,role,allowTargetOverlap)
if nargin<4,allowTargetOverlap=false;end
rows=cell(numel(routes),13);
roles=strings(numel(routes),1);seeds=roles;
for k=1:numel(routes)
    a=routes(k);
    ids=rxText(a.path,ctx);directions=dirText(a.path,ctx);
    if isfield(a,'transport')
        ids=joinText(ctx.model.nativeID(a.rx),';');
        directions=joinText(string(a.directions),';');
        roles(k)=joinText(outputReactionRoles(numel(a.rx)),';');
        seeds(k)=joinText(ctx.ids(a.seed),';');
    elseif role=="Enclosed_GSH_fallback"
        roles(k)=joinText(numberedLabels("r_GSH_",numel(a.path)),';');
    end
    cof=setdiff(find(a.net<-1e-8),a.start);
    otherOverlap=a.overlap;
    if isfield(a,'transport'),otherOverlap=setdiff(otherOverlap,ctx.neuronBufferedPools);end
    if allowTargetOverlap,otherOverlap=setdiff(otherOverlap,a.target);end
    rows(k,:)={k,role,ctx.ids(a.start),ctx.ids(a.target),numel(a.flux), ...
        joinText(ctx.ids(a.trace),' -> '),ids,directions, ...
        fluxText(a.flux,';'),equation(max(-a.net,0),max(a.net,0),ctx.model), ...
        joinText(ctx.ids(cof),';'),joinText(ctx.ids(a.overlap),';'),isempty(otherOverlap)};
end
T=cellTable(rows,{'RouteID','Block','FromID','ToID','ReactionCount','ConnectorTrace', ...
    'ReactionIDs','Directions','FluxMultipliers','NetEquation','AdditionalFeeds', ...
    'SharedWithAnderson','AndersonIsolationPassed'}, ...
    {'double','string','string','string','double','string','string','string','string','string','string','string','logical'});
if any(role==["Cytosolic_GSH_after_export" "Enclosed_GSH_fallback"])
    T.ReactionRoles=roles;T.InitialRecycledPools=seeds;
end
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



