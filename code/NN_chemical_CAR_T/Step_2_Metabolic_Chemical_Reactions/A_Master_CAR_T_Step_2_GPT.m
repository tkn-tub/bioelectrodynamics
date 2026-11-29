function results = A_Master_CAR_T_Step_2_GPT()
% Continue from saved Anderson structure 151 and Stage 3 routes 12838/12891.
% Press Run on the remote PC. This file uses the usual Puniya XML and COBRA
% setup. It does not need the earlier MATLAB files or their CSVs.
%
% Stages 1-3 are complete. Do not run the intracellular motif enumeration,
% direct antiport join, or indirect transport search again for this design.
% The saved reactions and directions are listed in restoreSavedMotif below.
% Only those selected reactions are replayed against the model.
%
% Single membrane cell-free layout: native c and m pools become [in].
% The membrane antiporters deliver carnitine and acetoacetate directly to
% the receiving pool. CRNtim and ACACt2m are therefore omitted. Search uses
% native c-only and m-only enzyme reactions projected into the common pool.
% The overlap checks use the projected identities, including shared CoA.
%
% Stage 4: search branches with 3 to 6 total reactions. Each branch uses
% two to five conversions ending at S or F and one independent sink.
% Both arms must begin at the same pool and use the same total count.
% The allowed pairs are 3+3, 4+4, 5+5 and 6+6, counting each sink.
% Stages 5 and 6 are complete. Reuse the 19 saved counters and 300 saved
% counter-to-neuron matches from the prior run. Their tables are embedded
% at the end of this file and the saved reactions are checked on reload.
% Stage 7: join the branches and counter/neuron with reaction reuse and
% noncurrency overlap checks. No kinetic conclusion follows from a match.
% The counter adds an extra sink to dI/dt. The S/F assignments specify
% which gate each branch drives. Relative speeds need kinetic data.
% Stages 8-10 connect cAMP and GSH, then write Step_2_Results.txt in the
% supplied yeast signal-map and reaction-block format.

cfg=struct('maxParticipants',16,'minBranchReactions',3,'maxBranchReactions',6, ...
    'maxBranchTestsPerDepth',200000,'maxBranchStatesPerDepth',20000, ...
    'maxBranchRailsPerDepth',2000,'maxBranchPairTests',200000,'maxBranchPairs',2000, ...
    'maxDesignTests',200000,'maxDesigns',2000, ...
    'maxSteps',6,'maxStates',8000,'maxExpansions',16000, ...
    'maxRoutesPerEndpoint',16,'maxInterfaceJoinTests',200000,'maxReportCandidates',10);
outputDir=fullfile(pwd,'CAR_T_Anderson_Ranked_Interfaces');
if ~isfolder(outputDir),mkdir(outputDir);end

codeRoot=addCodeParent();
modelName='Puniya2021_TNM1055.xml';
modelPath=fullfile(fileparts(mfilename('fullpath')),modelName);
if ~isfile(modelPath),modelPath=findNamed(codeRoot,modelName);end
assert(~isempty(modelPath),'Anderson:Model', ...
    'Could not find %s next to this file, in the current folder, or under the code folder.',modelName);
assert(exist('readCbModel','file')~=0,'Anderson:COBRA', ...
    'COBRA Toolbox readCbModel must be on the MATLAB path.');
model=normalizeModel(readCbModel(modelPath));
[base,comp,~,metadata]=readModelLayout(model,modelPath);
[R,P,grossKnown,~,sbmlEC]=readGrossStoichiometry(model,modelPath,metadata);
[ctx,motif,scaffold]=prepareContinuation(model,base,comp,R,P,grossKnown,sbmlEC,cfg);
writetable(scaffold,fullfile(outputDir,'04_Saved_Motif_151.csv'));
fprintf('Reused structure 151 and routes 12838/12891 | single membrane | I=%s | S=%s | F=%s.\n', ...
    ctx.ids(motif.I),ctx.ids(motif.S),ctx.ids(motif.F));

fprintf('Stage 4 | searching %d-%d reactions per arm, including its independent sink.\n', ...
    cfg.minBranchReactions,cfg.maxBranchReactions);
[slow,slowScan,slowAudit,slowDepth]=findBranchRails(motif.S,motif,ctx,cfg,"S");
[fast,fastScan,fastAudit,fastDepth]=findBranchRails(motif.F,motif,ctx,cfg,"F");
[branches,branchTable,branchScan,commonInputs]=joinBranches(slow,fast,ctx,cfg);
railTable=describeBranchRails(slow,fast,ctx);
terminalAudit=[slowAudit;fastAudit];depthCoverage=[slowDepth;fastDepth];
writetable(terminalAudit,fullfile(outputDir,'04_Branch_Terminal_Audit.csv'));
writetable(depthCoverage,fullfile(outputDir,'04_Branch_Depth_Coverage.csv'));
writetable(railTable,fullfile(outputDir,'04_Branch_Rails.csv'));
writetable(commonInputs,fullfile(outputDir,'04_Equal_Length_Common_Inputs.csv'));
writetable(branchTable,fullfile(outputDir,'04_Branch_Pairs.csv'));
fprintf('Stage 4 | %d S rails | %d F rails | %d common input/length combinations | %d compatible pairs.\n', ...
    numel(slow),numel(fast),height(commonInputs),numel(branches));

[counters,neurons,counterTable,neuronTable,neuronCoverage]=restoreDownstream(outputDir,ctx,motif);
fprintf('Stages 5 and 6 | reused %d counters and %d counter-to-neuron matches.\n', ...
    numel(counters),numel(neurons));
[designs,designScan]=joinDesigns(branches,neurons,counters,ctx,cfg);
writetable(designs,fullfile(outputDir,'07_Complete_Designs.csv'));
summary=struct2table([slowScan;fastScan;branchScan;designScan]);
writetable(summary,fullfile(outputDir,'07_Equal_Branch_Search_Coverage.csv'));
fprintf('Stage 7 | %d complete stoichiometric designs | reports in %s.\n',height(designs),outputDir);
[interfaces,reportFile]=finishInterfaceBlocks(outputDir,ctx,motif,scaffold,slow,fast,branches, ...
    designs,counters,neurons,counterTable,neuronTable,cfg);
results=struct('scaffold',scaffold,'branchTerminalAudit',terminalAudit,'branchDepthCoverage',depthCoverage, ...
    'branchRails',railTable,'commonBranchInputs',commonInputs,'branchPairs',branchTable, ...
    'counters',counterTable,'neurons',neuronTable,'designs',designs, ...
    'coverage',summary,'neuronCoverage',neuronCoverage, ...
    'interfaces',interfaces,'reportFile',reportFile);
end

function [ctx,motif,T]=prepareContinuation(model,base,comp,R,P,known,sbmlEC,cfg)
% Preserve each compound's exact chemical ID and combine just c and m.
nativeIDs=string(model.mets(:));
inside=ismember(comp,["c","m"]);
projected=nativeIDs;
projected(inside)=base(inside)+"[in]";
[ids,first,map]=unique(projected,'stable');
M=sparse(map,(1:numel(map))',ones(numel(map),1),numel(ids),numel(map));
currency=ismember(lower(base(first)),defaultCurrencyIDs());
PR=M*R;PP=M*P;
projectedModel=struct('mets',{cellstr(ids)},'rxns',{model.rxns});
[motif,T]=restoreSavedMotif(model,projectedModel,R,P,PR,PP,known,ids,currency);
names=string(model.rxns(:));
n=numel(names);valid=false(n,1);ec=cell(n,1);genes=cell(n,1);
geneIDs=string(model.genes(:));
hasGeneMatrix=isfield(model,'rxnGeneMat') ...
    &&isequal(size(model.rxnGeneMat),[n numel(geneIDs)]);
for j=1:n
    participants=find(R(:,j)+P(:,j)>1e-8);
    if isempty(participants)||numel(participants)>cfg.maxParticipants,continue;end
    % These are reconstituted enzymes from either native block. Spatially
    % coupled reactions cannot be treated as a single enzyme in the vessel.
    if ~inside(participants(1))||any(comp(participants)~=comp(participants(1))),continue;end
    if ~any(PR(:,j)>1e-8)||~any(PP(:,j)>1e-8),continue;end
    valid(j)=true;
    ec{j}=unique([completeECTokens(sbmlEC(j));modelECTokens(model,j)],'stable');
    genes{j}=strings(0,1);
    if hasGeneMatrix,genes{j}=geneIDs(find(model.rxnGeneMat(j,:)));end
    if isempty(genes{j})&&(~isempty(model.grRules{j})||~isempty(model.rules{j}))
        [~,g]=decodeGPR(string(model.grRules{j}),string(model.rules{j}),geneIDs);
        gs=split(g,";");
        genes{j}=gs(gs~="");
    end
end
forward=find(valid&model.ub>0);reverse=find(valid&model.lb<0);
rx=[forward;reverse];direction=[ones(numel(forward),1);-ones(numel(reverse),1)];
A=[PR(:,forward) PP(:,reverse)];B=[PP(:,forward) PR(:,reverse)];
scale=nan(numel(rx),1);parts=cell(numel(rx),1);oneIn=parts;oneOut=parts;
from=cell(numel(ids),1);to=from;
for o=1:numel(rx)
    parts{o}=find(A(:,o)+B(:,o)>1e-8&~currency);
    [factor,ok]=primitiveReactionScale(A(:,o),B(:,o));
    if ~ok,continue;end
    scale(o)=factor;
    a=A(:,o)*factor;b=B(:,o)*factor;
    oneIn{o}=find(abs(a-1)<1e-8&b<1e-8&~currency);
    oneOut{o}=find(abs(b-1)<1e-8&a<1e-8&~currency);
    for i=reshape(oneIn{o},1,[]),from{i}(end+1)=o;end
    for i=reshape(oneOut{o},1,[]),to{i}(end+1)=o;end
end
ctx=struct('ids',ids,'names',names,'model',projectedModel,'rx',rx, ...
    'direction',direction,'A',A,'B',B,'scale',scale,'known',known(rx), ...
    'hasEC',~cellfun(@isempty,ec(rx)),'ec',{ec},'genes',{genes}, ...
    'currency',currency,'parts',{parts},'oneIn',{oneIn},'oneOut',{oneOut}, ...
    'from',{from},'to',{to});
reportModel=model;
reportModel.mets=projectedModel.mets;
if isfield(model,'metNames')&&numel(model.metNames)==numel(nativeIDs)
    reportModel.metNames=model.metNames(first);
end
ctx.reportContext=struct('model',reportModel,'R',PR,'P',PP,'sbmlEC',sbmlEC);
end

function [motif,T]=restoreSavedMotif(model,projected,R,P,PR,PP,known,ids,currency)
% Structure 151, core 994, linear sink 1682, pair-loss 18.
% Route 12838: r2514e + CRNtim reverse. Route 12891: r2079 reverse + ACACt2m.
% Replay just these saved IDs. The mitochondrial legs are documented in the
% output, and the shared receiving compartment makes them unnecessary.
saved=["r2514e";"r2079";"2M3OVCOAm";"CSNAT2m";"r0321";"3HPVSTETCOAhcm";"CRNtim";"ACACt2m"];
direction=[1;-1;-1;-1;1;1;-1;1];
role=["S_antiport";"F_antiport";"Production_1";"Production_2"; ...
    "Single_I_loss";"Pair_loss";"Saved_S_mitochondrial_leg";"Saved_F_mitochondrial_leg"];
[found,rx]=ismember(saved,string(model.rxns(:)));
assert(all(found),'Anderson:Checkpoint','The loaded model is missing a saved structure 151 reaction.');
assert(all(known(rx))&&all((direction==1&model.ub(rx)>0)|(direction==-1&model.lb(rx)<0)), ...
    'Anderson:Checkpoint','Structure 151 requires its saved directions and gross SBML stoichiometry.');
nEq=strings(numel(rx),1);pEq=nEq;
retained=[true(6,1);false(2,1)];
A=PR(:,rx);B=PP(:,rx);
rev=direction<0;A(:,rev)=PP(:,rx(rev));B(:,rev)=PR(:,rx(rev));
for k=1:numel(rx)
    a=R(:,rx(k));b=P(:,rx(k));
    if rev(k),[a,b]=deal(b,a);end
    nEq(k)=equation(a,b,model);
    if retained(k),pEq(k)=equation(A(:,k),B(:,k),projected);end
end
[found,i]=ismember(["coa[in]","hdcea[in]","pyr[in]","crn[in]","acac[in]"],ids);
assert(all(found)&&~any(currency(i)), ...
    'Anderson:Checkpoint','The saved motif species are missing or classified as currency.');
net=B-A;
w=[1;2];
coreBalance=net(:,3:4)*w;
intermediates=any(A(:,3:4)>1e-8,2)&any(B(:,3:4)>1e-8,2)&~currency;
intermediates(i(1))=false;
assert(abs(A(i(1),3:4)*w-1)<1e-8&&abs(B(i(1),3:4)*w-2)<1e-8 ...
    && all(abs(coreBalance(intermediates))<1e-8)&&abs(net(i(1),5)+1)<1e-8 ...
    && abs(net(i(1),6)+2)<1e-8 ...
    && net(i(2),1)<0&&net(i(3),2)<0&&net(i(4),1)>0&&net(i(5),2)>0 ...
    && net(i(4),3:4)*w<0&&net(i(5),5)<0, ...
    'Anderson:Checkpoint','The saved motif feeds or CoA stoichiometry changed.');
motif=struct('I',i(1),'S',i(2),'F',i(3),'rx',rx(retained), ...
    'parts',find(any(A(:,retained)+B(:,retained)>1e-8,2)&~currency));
T=table(role,saved,direction,retained,nEq,pEq, ...
    'VariableNames',{'Role','ReactionID','Direction','UsedInSingleMembrane','NativeEquation','SingleMembraneEquation'});
end

function [rails,scan,audit,depthTable]=findBranchRails(target,motif,ctx,cfg,role)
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
    if ~isempty(overlap),status="overlap_with_saved_motif";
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
depthRows=cell(cfg.maxBranchReactions-1,11);
for d=1:cfg.maxBranchReactions-1
    next=frontier([]);tests=0;kept=0;testCap=false;stateCap=false;railCap=false;
    for k=1:numel(frontier)
        state=frontier(k);
        node=state.trace(1);allowed=[];producers=ctx.to{node};
        if d==1,allowed=target;producers=passes;end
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
                if d+1>=cfg.minBranchReactions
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
                if d+1<cfg.maxBranchReactions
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

function [pairs,T,scan,inputs]=joinBranches(slow,fast,ctx,cfg)
pairs=struct('slow',{},'fast',{},'input',{},'rx',{},'parts',{});
scan=searchCount("equal_length_branch_pair");
rows=cell(0,9);
sLength=arrayfun(@(r)numel(r.path),slow);
fLength=arrayfun(@(r)numel(r.path),fast);
sInput=[slow.input];fInput=[fast.input];
% Join by length and exact input together. A common input alone is not
% enough. The length includes the independent sink at the end of each arm.
sKeys=[sLength(:) sInput(:)];
fKeys=[fLength(:) fInput(:)];
common=intersect(sKeys,fKeys,'rows');
[~,slowGroup]=ismember(sKeys,common,'rows');
[~,fastGroup]=ismember(fKeys,common,'rows');
inputRows=cell(size(common,1),6);
for k=1:size(common,1)
    d=common(k,1);input=common(k,2);
    si=find(slowGroup==k);fi=find(fastGroup==k);
    before=numel(pairs);
    if ~scan.LimitReached
        for s=reshape(si,1,[])
            for f=reshape(fi,1,[])
                if scan.Tests>=cfg.maxBranchPairTests||numel(pairs)>=cfg.maxBranchPairs
                    scan.LimitReached=true;break;
                end
                scan.Tests=scan.Tests+1;
                a=slow(s);b=fast(f);rx=ctx.rx([a.path b.path]);
                if numel(unique(rx))~=numel(rx) ...
                        ||~isempty(setdiff(intersect(a.parts,b.parts),input)) ...
                        ||~controlsOK(rx,ctx),continue;end
                pairs(end+1)=struct('slow',s,'fast',f,'input',input,'rx',rx, ...
                    'parts',union(a.parts,b.parts)); %#ok<AGROW>
                rows(end+1,:)={numel(pairs),s,f,ctx.ids(input),ctx.ids(a.signal),ctx.ids(b.signal), ...
                    d,d,2*d}; %#ok<AGROW>
            end
            if scan.LimitReached,break;end
        end
    end
    inputRows(k,:)={ctx.ids(input),d,numel(si),numel(fi), ...
        numel(pairs)-before,~scan.LimitReached};
end
scan.Kept=numel(pairs);
T=cellTable(rows,{'BranchPairID','SlowRailID','FastRailID','CommonInputID','S_ID','F_ID', ...
    'S_ReactionsWithSink','F_ReactionsWithSink','TotalReactionsWithSinks'}, ...
    {'double','double','double','string','string','string','double','double','double'});
inputs=cellTable(inputRows,{'CommonInputID','ReactionsPerArm','SlowRails','FastRails', ...
    'CompatibleBranchPairs','PairChecksCompleteForRetainedRails'}, ...
    {'string','double','double','double','double','logical'});
end

function [counters,neurons,C,N,coverage]=restoreDownstream(folder,ctx,motif)
% Stages 5 and 6 were completed in CAR_T_Anderson_Continuation. Rehydrate
% the saved directions and overlap supports for the final join. This only
% validates saved rows. No counter or neuron enumeration is called here.
writeBundledDownstream(folder);
read=@(name)readtable(fullfile(folder,name),'TextType','string');
C=read('05_Counter_Candidates.csv');
N=read('06_Neuron_Candidates.csv');
coverage=read('06_Neuron_Search_Coverage.csv');
keys=ctx.names(ctx.rx)+"|"+string(ctx.direction);
[found,output]=ismember(string(C.C_ID),ctx.ids);
assert(all(found)&&height(C)==19&&height(N)==300&&all(string(C.I_ID)==ctx.ids(motif.I)), ...
    'Anderson:Checkpoint','The saved counter and neuron inventory could not be restored.');
counters=repmat(struct('output',0,'path',[],'parts',[]),height(C),1);
for k=1:height(C)
    formation=savedPath(C.FormationReactionID(k),C.FormationDirection(k),keys);
    leak=savedPath(C.LeakReactionID(k),C.LeakDirection(k),keys);
    c=output(k);
    assert(ismember(motif.I,ctx.oneIn{formation}) ...
        && ctx.B(c,formation)>1e-8&&ctx.A(c,formation)<1e-8 ...
        && ismember(c,ctx.oneIn{leak}) ...
        && all(ctx.known([formation leak])) ...
        && isolated(formation,motif.rx,motif.parts,motif.I,ctx) ...
        && isolated(leak,motif.rx,motif.parts,[],ctx) ...
        && isolated(leak,ctx.rx(formation),ctx.parts{formation},c,ctx), ...
        'Anderson:Checkpoint','Counter %d does not match the loaded model.',C.CounterID(k));
    counters(k)=struct('output',c,'path',[formation leak], ...
        'parts',union(ctx.parts{formation},ctx.parts{leak}));
end
[found,parent]=ismember(N.CounterID,C.CounterID);
assert(all(found),'Anderson:Checkpoint','A saved neuron refers to a missing counter.');
neurons=repmat(struct('counter',0,'path',[],'parts',[]),height(N),1);
for k=1:height(N)
    c=counters(parent(k));
    path=savedPath(split(string(N.ConversionReactionIDs(k)),";"), ...
        str2double(split(string(N.ConversionDirections(k)),";")),keys);
    sink=savedPath(N.OutputRemovalReactionID(k),N.OutputRemovalDirection(k),keys);
    [present,trace]=ismember(split(string(N.MetabolitePath(k))," -> "),ctx.ids);
    assert(all(present)&&numel(trace)==numel(path)+1&&trace(1)==c.output ...
        && ctx.ids(trace(end))==string(N.NeuronOutputID(k)) ...
        && numel(path)==N.ConversionCount(k), ...
        'Anderson:Checkpoint','The saved neuron connector trace changed.');
    path=[path sink];parts=[];allowed=c.output;
    upstream=union(motif.parts,c.parts);used=[motif.rx;ctx.rx(c.path(:))];
    for j=1:numel(path)
        o=path(j);
        assert(ismember(trace(j),ctx.oneIn{o})&&ctx.hasEC(o) ...
            && (j==numel(path)||ismember(trace(j+1),ctx.oneOut{o})) ...
            && isolated(o,used,upstream,allowed,ctx) ...
            && isolated(o,[],parts,trace(j),ctx), ...
            'Anderson:Checkpoint','Neuron %d does not match the loaded model.',N.NeuronID(k));
        allowed=[];used(end+1)=ctx.rx(o);parts=union(parts,ctx.parts{o}); %#ok<AGROW>
    end
    neurons(k)=struct('counter',parent(k),'path',path,'parts',parts);
end
end

function path=savedPath(ids,directions,keys)
[found,path]=ismember(string(ids(:))+"|"+string(directions(:)),keys);
assert(all(found),'Anderson:Checkpoint','A saved downstream reaction direction is missing.');
path=reshape(path,1,[]);
end

function [T,scan]=joinDesigns(branches,neurons,counters,ctx,cfg)
scan=searchCount("complete_design");rows=cell(0,7);
for b=1:numel(branches)
    branch=branches(b);
    for n=1:numel(neurons)
        if scan.Tests>=cfg.maxDesignTests||size(rows,1)>=cfg.maxDesigns
            scan.LimitReached=true;break;
        end
        scan.Tests=scan.Tests+1;
        neuron=neurons(n);c=counters(neuron.counter);
        rx=[branch.rx(:);ctx.rx(c.path(:));ctx.rx(neuron.path(:))];
        if numel(unique(rx))~=numel(rx)||~isempty(intersect(branch.parts,union(c.parts,neuron.parts))) ...
                ||~controlsOK(rx,ctx),continue;end
        rows(end+1,:)={size(rows,1)+1,151,b,neuron.counter,n, ...
            ctx.ids(branch.input),ctx.ids(c.output)}; %#ok<AGROW>
    end
    if scan.LimitReached,break;end
end
scan.Kept=size(rows,1);
T=cellTable(rows,{'DesignID','StructureID','BranchPairID','CounterID','NeuronID','CommonInputID','CounterOutputID'}, ...
    {'double','double','double','double','double','string','string'});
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
    if ~ismissing(gr) && gr~="" && lower(gr)~="nan"
        gpr=gr;status="grRules";
        % grRules may contain gene IDs rather than x(i). Keep original text.
        % Recover gene membership from exact gene tokens where possible.
        present=strings(0,1);
        for j=1:numel(genes)
            if ~isempty(regexp(char(gr),['(?<![A-Za-z0-9_.-])' regexptranslate('escape',char(genes(j))) '(?![A-Za-z0-9_.-])'],'once'))
                present(end+1,1)=genes(j); %#ok<AGROW>
            end
        end
        glist=join(present,';');
    end
    if (gpr=="" || glist=="") && rule~="" && ~ismissing(rule) && lower(rule)~="nan"
        tok=regexp(char(rule),'x\((\d+)\)','tokens');
        if ~isempty(tok)
            idx=unique(cellfun(@(v)str2double(v{1}),tok),'stable');
            if any(idx<1 | idx>numel(genes) | ~isfinite(idx))
                status="invalid_gene_index";return;
            end
            glist=join(genes(idx),';');
            gpr=rule;
            [st,en,tokens]=regexp(char(rule),'x\((\d+)\)','start','end','tokens');
            chars=char(rule);
            for q=numel(st):-1:1
                ix=str2double(tokens{q}{1});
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


function [result,reportFile]=finishInterfaceBlocks(outputDir,ctx,motif,scaffold,slow,fast,branches, ...
    designs,counters,neurons,C,N,cfg)
% Work from the branch and design objects from this run. In particular,
% a fast-arm input is provisional when there is no matched S/F pair.
[found,pool]=ismember(["camp[in]","amp[in]","gthrd[in]","gthox[in]"],ctx.ids);
assert(all(found)&&~any(ctx.currency(pool)),'Anderson:Interfaces', ...
    'Expected noncurrency cAMP, AMP, GSH and GSSG pools in the Puniya model.');
G=buildInterfaceGraph(ctx);
targets=[branches.input];
scope="matched_equal_length_S_F";
if isempty(targets),targets=[fast.input];scope="retained_F_arm_only";end
fprintf('Block 0 | tracing cAMP to %d selected input pools.\n',numel(unique(targets)));
[block0,inputCoverage]=searchBlock0(pool(1),pool(2),targets,scope,ctx,motif,G,cfg);
inputRoutes=describeRoutes(block0,ctx,"cAMP_to_candidate_m_in");
inputLinks=linkFastRails(block0,fast,ctx);
writetable(inputRoutes,fullfile(outputDir,'08_Block0_Routes.csv'));
writetable(inputCoverage,fullfile(outputDir,'08_Block0_Coverage.csv'));
writetable(inputLinks,fullfile(outputDir,'08_Block0_Provisional_Fast_Branch_Links.csv'));

fprintf('Output block | tracing saved m_Nd pools to reduced glutathione.\n');
[output,outputCoverage]=searchGlutathioneOutputs(pool(3),pool(4),N,ctx,motif,G,cfg);
outputRoutes=describeRoutes(output,ctx,"m_Nd_to_GSH_via_GTHS");
outputLinks=linkNeuronOutputs(output,neurons,counters,C,N,ctx);
writetable(outputRoutes,fullfile(outputDir,'09_Glutathione_Routes.csv'));
writetable(outputCoverage,fullfile(outputDir,'09_Glutathione_Coverage.csv'));
writetable(outputLinks,fullfile(outputDir,'09_Glutathione_Neuron_Links.csv'));

[complete,joinCapped]=joinInterfaces(designs,branches,neurons,counters,N,block0,output,outputLinks,ctx,cfg);
[gSteps,bSteps,order]=rankCompleteInterfaces(complete,block0,output);
complete.Block0Steps=bSteps;
complete.GlutathioneSteps=gSteps;
complete.TotalAddedSteps=bSteps+gSteps;
complete=complete(order,:);
writetable(complete,fullfile(outputDir,'10_Complete_Interface_Designs.csv'));
[previews,previewCapped]=rankInterfacePreviews(inputLinks,outputLinks,fast,counters,neurons,C,N,block0,output,ctx,cfg);
writetable(previews,fullfile(outputDir,'10_Ranked_Interface_Previews.csv'));
status=table(151,numel(fast),numel(branches),height(designs),nnz(inputLinks.AndersonIsolationPassed), ...
    height(inputLinks),height(outputLinks),height(complete),joinCapped,height(previews),previewCapped, ...
    'VariableNames',{'StructureID','FastRails','EqualLengthBranchPairs','BranchCounterNeuronDesigns', ...
    'StrictProvisionalFastLinks','AllProvisionalFastLinks','GlutathioneNeuronLinks', ...
    'CompleteInputToOutputDesigns','CompleteJoinLimitReached','RankedInterfacePreviews','PreviewSearchLimitReached'});
writetable(status,fullfile(outputDir,'10_Interface_Block_Summary.csv'));

reportFile=fullfile(outputDir,'Step_2_Results.txt');
writeRateLookupReport(reportFile,ctx,motif,scaffold,fast,slow,branches,designs,complete,previews, ...
    counters,neurons,C,N,block0,inputLinks,output,outputLinks,cfg);
fprintf('Step 2 report | %s | %d complete cAMP-to-glutathione designs.\n',reportFile,height(complete));
result=struct('block0Routes',inputRoutes,'block0Coverage',inputCoverage,'block0FastLinks',inputLinks, ...
    'glutathioneRoutes',outputRoutes,'glutathioneCoverage',outputCoverage, ...
    'glutathioneNeuronLinks',outputLinks,'completeDesigns',complete,'rankedPreviews',previews,'summary',status);
end

function [T,capped]=joinInterfaces(designs,branches,neurons,counters,N,block0,output,links,ctx,cfg)
% Stage 7 has already joined both equal-length arms to the counter/neuron.
% Recheck both added routes against this particular design and one another.
rows=cell(0,5);capped=false;tests=0;
isolatedInput=find(arrayfun(@(x)isempty(x.overlap),block0));
for d=1:height(designs)
    br=branches(designs.BranchPairID(d));n=designs.NeuronID(d);
    neuron=neurons(n);counter=counters(neuron.counter);
    nrx=ctx.rx([neuron.path counter.path]);nparts=union(neuron.parts,counter.parts);
    in=isolatedInput([block0(isolatedInput).target]==br.input);
    out=links.OutputRouteID(links.NeuronID==N.NeuronID(n));
    for i=reshape(in,1,[])
        a=block0(i);arx=ctx.rx(a.path);
        if any(ismember(arx,[br.rx(:);nrx(:)])) ...
                ||~isempty(setdiff(intersect(a.parts,br.parts),br.input)) ...
                ||~isempty(intersect(a.parts,nparts)),continue;end
        for j=reshape(out,1,[])
            if tests>=cfg.maxInterfaceJoinTests||size(rows,1)>=cfg.maxDesigns
                capped=true;break;
            end
            tests=tests+1;b=output(j);brx=ctx.rx(b.path);
            if any(ismember(brx,[arx(:);br.rx(:)])) ...
                    ||~isempty(intersect(b.parts,union(a.parts,br.parts))),continue;end
            rows(end+1,:)={size(rows,1)+1,designs.DesignID(d),i,j,ctx.ids(br.input)}; %#ok<AGROW>
        end
        if capped,break;end
    end
    if capped,break;end
end
T=cellTable(rows,{'CompleteID','Stage7DesignID','Block0RouteID','OutputRouteID','CommonInputID'}, ...
    {'double','double','double','double','string'});
end

function [T,capped]=rankInterfacePreviews(inputLinks,outputLinks,fast,counters,neurons,C,N,block0,output,ctx,cfg)
% A diagnostic can show both complete connector paths when the scope is
% explicit. Check the union of the fast arm and both new blocks against
% the selected counter and neuron. Block 0 may carry only its existing
% reported Anderson overlap. Such rows are not complete circuit designs.
rows=cell(0,10);capped=false;tests=0;
inSteps=arrayfun(@(i)numel(block0(i).path),inputLinks.Block0RouteID);
outSteps=outputLinks.OutputReactionCount;
[~,nr]=ismember(outputLinks.NeuronID,N.NeuronID);
[~,fr]=ismember(inputLinks.FastRailID,[fast.id]);
assert(all(nr>0)&&all(fr>0),'Anderson:Report','An interface link has a missing parent.');
for total=2:(2*cfg.maxSteps)
    d=(max(1,total-cfg.maxSteps):min(cfg.maxSteps,total-1))';
    [~,order]=sortrows([max(d,total-d) d]);
    for a=reshape(d(order),1,[])
        left=find(inSteps==a);
        right=find(outSteps==total-a);
        if isempty(left)||isempty(right),continue;end
        [~,lf]=sortrows([double(~inputLinks.AndersonIsolationPassed(left)), ...
            inputLinks.FastArmReactionsWithSink(left),inputLinks.FastRailID(left),inputLinks.Block0RouteID(left)]);
        left=left(lf);
        for il=reshape(left,1,[])
            b=block0(inputLinks.Block0RouteID(il));
            rail=fast(fr(il));
            upstreamParts=union(b.parts,rail.parts);
            upstreamRx=ctx.rx([b.path rail.path]);
            for ol=reshape(right,1,[])
                if tests>=cfg.maxInterfaceJoinTests||size(rows,1)>=cfg.maxReportCandidates
                    capped=true;break;
                end
                tests=tests+1;n=neurons(nr(ol));c=counters(n.counter);
                g=output(outputLinks.OutputRouteID(ol));
                downstreamParts=union(g.parts,union(c.parts,n.parts));
                downstreamRx=ctx.rx([g.path c.path n.path]);
                if any(ismember(upstreamRx,downstreamRx)) ...
                        ||~isempty(intersect(upstreamParts,downstreamParts)),continue;end
                rows(end+1,:)={size(rows,1)+1,rail.id,C.CounterID(n.counter),N.NeuronID(nr(ol)), ...
                    inputLinks.Block0RouteID(il),outputLinks.OutputRouteID(ol),a,total-a,total, ...
                    joinText(ctx.ids(b.overlap),';')}; %#ok<AGROW>
            end
            if capped,break;end
        end
        if capped,break;end
    end
    if capped,break;end
end
T=cellTable(rows,{'PreviewRank','FastRailID','CounterID','NeuronID','Block0RouteID','OutputRouteID', ...
    'Block0Steps','GlutathioneSteps','TotalAddedSteps','Block0SharedWithAnderson'}, ...
    {'double','double','double','double','double','double','double','double','double','string'});
end

function [d,a,ranked]=rankCompleteInterfaces(T,block0,output)
a=reshape(arrayfun(@(x)numel(block0(x).path),T.Block0RouteID),[],1);
d=reshape(arrayfun(@(x)numel(output(x).path),T.OutputRouteID),[],1);
if isempty(T),ranked=zeros(0,1);return;end
[~,ranked]=sortrows([a+d max(a,d) a T.Stage7DesignID T.CompleteID]);
end

function writeRateLookupReport(filename,ctx,motif,scaffold,rails,slow,branches,designs,complete,previews, ...
    counters,neurons,C,N,block0,inputLinks,output,outputLinks,cfg)
[fid,message]=fopen(filename,'wt','n','UTF-8');
assert(fid>=0,'Anderson:Report','Could not write %s: %s',filename,message);
closeFile=onCleanup(@()fclose(fid)); %#ok<NASGU>
report(fid,'BLOCK 0 -> FAST/SLOW BRANCHES -> ANDERSON CANCELLER -> CONSUMING COUNTER -> ONE CONSUMING NEURON -> GLUTATHIONE');
report(fid,'Model: Puniya2021_TNM1055.xml; structure 151; single-membrane cell-free projection.');
report(fid,'Direction policy: +1/-1 relative to model.S. Equations are printed in the selected direction.');
report(fid,'Branch length includes its independent sink. Internal steps use m_Fmid_XX/r_Fmid_XX or m_Smid_XX/r_Smid_XX.');
report(fid,'Legacy m_out is the neuron signal m_Nd_1. The glutathione endpoint is m_GSH.');
report(fid,'Ranking: fewest combined reactions added by Block 0 and the GSH block, then shorter longest added block.');
report(fid,'Ranks apply to retained routes within the configured depth and search budgets.');
step2Section(fid,'SEARCH COUNTS: FOUND VERSUS PRINTED');
report(fid,sprintf('Fast rails: %d. Slow rails: %d. Equal-length S/F pairs: %d.', ...
    numel(rails),numel(slow),numel(branches)));
report(fid,sprintf('Counter-to-neuron matches: %d. Linked glutathione candidates: %d.',height(N),height(outputLinks)));
report(fid,sprintf('Distinct complete motifs found: %d; complete motifs printed: %d.', ...
    height(complete),min(height(complete),cfg.maxReportCandidates)));
if ~isempty(complete)
    [~,~,order]=rankCompleteInterfaces(complete,block0,output);
    for k=1:min(numel(order),cfg.maxReportCandidates)
        record=complete(order(k),:);
        d=designs(designs.DesignID==record.Stage7DesignID,:);
        br=branches(d.BranchPairID);n=d.NeuronID;c=neurons(n).counter;
        writeRateCandidate(fid,k,ctx,motif,scaffold,rails(br.fast),slow(br.slow), ...
            block0(record.Block0RouteID),counters(c),neurons(n),C.CounterID(c), ...
            N(n,:),output(record.OutputRouteID),"complete");
    end
    return;
end
if ~isempty(previews)
    report(fid,'Both connector paths are present in each partial preview. The slow arm is unassigned.');
    for k=1:min(height(previews),cfg.maxReportCandidates)
        d=previews(k,:);
        f=find([rails.id]==d.FastRailID,1);
        n=find(N.NeuronID==d.NeuronID,1);c=neurons(n).counter;
        writeRateCandidate(fid,k,ctx,motif,scaffold,rails(f),[], ...
            block0(d.Block0RouteID),counters(c),neurons(n),C.CounterID(c), ...
            N(n,:),output(d.OutputRouteID),"both_interfaces");
    end
    return;
end

% A single-block fallback keeps the verified endpoint equations available
% without printing a circuit with an unassigned added block.
report(fid,'No compatible combined preview among the retained routes. Shortest verified links are printed by interface.');
rank=0;
if ~isempty(inputLinks)
    count=reshape(arrayfun(@(i)numel(block0(i).path),inputLinks.Block0RouteID),[],1);
    [~,order]=sortrows([count double(~inputLinks.AndersonIsolationPassed), ...
        inputLinks.FastArmReactionsWithSink inputLinks.FastRailID inputLinks.Block0RouteID]);
    p=inputLinks(order(1),:);f=find([rails.id]==p.FastRailID,1);
    rank=1;
    writeRateCandidate(fid,rank,ctx,motif,scaffold,rails(f),[], ...
        block0(p.Block0RouteID),[],[],0,N([],:),[],"input_only");
else
    report(fid,'No retained cAMP-to-m_in link to print.');
end
if ~isempty(outputLinks)
    [~,order]=sortrows([outputLinks.OutputReactionCount outputLinks.NeuronID outputLinks.OutputRouteID]);
    p=outputLinks(order(1),:);n=find(N.NeuronID==p.NeuronID,1);c=neurons(n).counter;
    writeRateCandidate(fid,rank+1,ctx,motif,scaffold,[],[],[],counters(c),neurons(n), ...
        C.CounterID(c),N(n,:),output(p.OutputRouteID),"output_only");
else
    report(fid,'No retained m_Nd-to-glutathione link to print.');
end
end

function writeRateCandidate(fid,k,ctx,motif,scaffold,rail,slow,b0,counter,neuron,cid,N,output,scope)
complete=scope=="complete";
showInput=scope~="output_only";showOutput=scope~="input_only";
if ~isempty(b0)&&~isempty(output)
    report(fid,sprintf('\nRANK %d | Block 0 reactions=%d | GSH reactions=%d | total added=%d', ...
        k,numel(b0.path),numel(output.path),numel(b0.path)+numel(output.path)));
elseif ~isempty(b0)
    report(fid,sprintf('\nRANK %d | Block 0 reactions=%d | input link only',k,numel(b0.path)));
else
    report(fid,sprintf('\nRANK %d | GSH reactions=%d | output link only',k,numel(output.path)));
end
if complete
    step2Section(fid,sprintf('CANDIDATE %d | COMPLETE STRUCTURAL CIRCUIT',k));
else
    step2Section(fid,sprintf('CANDIDATE %d | PARTIAL PARENT, NOT A COMPLETE CIRCUIT',k));
end
report(fid,sprintf('Anderson structure=151; counter=%d; single membrane.',cid));
report(fid,sprintf('S/F control interfaces matched: %d.',~isempty(rail)&&~isempty(slow)));
r=ctx.reportContext;
[found,ports]=ismember(["2m3ovcoa[in]","crn[in]","pcrn[in]","ppcoa[in]","acac[in]"],ctx.ids);
assert(all(found),'Anderson:Report','The saved motif ports are missing.');
r.signalIndices=[motif.I motif.S motif.F ports(:)'];
r.signalLabels=["I","m_Sd","m_Fd","X_1","X_2","W_1","m_I_mid_01","m_F_feed"];
fRoles=strings(1,0);sRoles=fRoles;nRoles=fRoles;
if ~isempty(rail)
    [ix,names,fRoles]=labelConversions(rail.trace,"m_in","m_F","r_F");
    r.signalIndices=[r.signalIndices ix];r.signalLabels=[r.signalLabels names];
end
if ~isempty(slow)
    [ix,names,sRoles]=labelConversions(slow.trace,"m_in","m_S","r_S");
    r.signalIndices=[r.signalIndices ix];r.signalLabels=[r.signalLabels names];
end
if ~isempty(neuron)
    [ok,trace]=ismember(split(string(N.MetabolitePath), " -> "),ctx.ids);
    assert(all(ok),'Anderson:Report','Neuron connector IDs are missing.');
    [ix,names,nRoles]=labelConversions(trace(:)',"m_Nin_1","m_N","r_N");
    r.signalIndices=[r.signalIndices ix trace(1) trace(end)];
    r.signalLabels=[r.signalLabels names "m_c" "m_out"];
end
if ~isempty(b0)
    middle=b0.trace(2:end-1);
    r.signalIndices=[r.signalIndices b0.start middle];
    r.signalLabels=[r.signalLabels "cAMP" numberedLabels("m_B0_",numel(middle))];
end
if ~isempty(output)
    middle=output.trace(2:end-1);
    r.signalIndices=[r.signalIndices middle output.target];
    r.signalLabels=[r.signalLabels numberedLabels("m_GSHmid_",numel(middle)) "m_GSH"];
end
% Signal rows preserve the reference format: label : ID | name.
report(fid,'SIGNAL METABOLITE MAP');
labels=unique(r.signalLabels,'stable');
for name=reshape(labels,1,[])
    i=r.signalIndices(find(r.signalLabels==name,1));
    step2Signal(fid,name,i,r.model);
end

if showInput
    assert(~isempty(b0)&&~isempty(rail)&&b0.target==rail.input, ...
        'Anderson:Report','The printed input block must end at the selected m_in.');
    step2Section(fid,'BLOCK 0: cAMP TO m_in');
    prefix="r_CAMP";
    if ~isempty(b0.overlap)
        prefix="r_CAMP_DIAGNOSTIC";
        report(fid,'  Connection status: diagnostic only.');
        report(fid,['  Shared downstream noncurrency species outside m_in: ' ...
            char(joinText(ctx.ids(b0.overlap),'; '))]);
    end
    printInterfaceBlock(fid,b0,prefix,ctx,r,false);
    step2Section(fid,'FAST AND SLOW BRANCHES');
    report(fid,sprintf('  Saved fast rail %d; %d reactions including the independent sink.', ...
        rail.id,numel(rail.path)));
    printReportPath(fid,rail.path,fRoles,ctx,r);
    if isempty(slow)
        report(fid,'  Slow branch: UNASSIGNED in this candidate.');
    else
        report(fid,sprintf('  Slow rail %d; %d reactions including the independent sink.', ...
            slow.id,numel(slow.path)));
        printReportPath(fid,slow.path,sRoles,ctx,r);
    end
end

step2Section(fid,'ANDERSON CANCELLER: PRODUCTION CORE AND TWO REMOVAL TERMS');
step2Section(fid,'EQ. BLOCK 1: I + X -> 2 I + W');
savedReportReaction(fid,'r_T_S',1,scaffold,ctx,r);
savedReportReaction(fid,'r_I_production_01',3,scaffold,ctx,r);
report(fid,'  Core flux multiplier per normalized turnover: 1');
savedReportReaction(fid,'r_I_production_02',4,scaffold,ctx,r);
report(fid,'  Core flux multiplier per normalized turnover: 2');
report(fid,'  Actual I accounting: 1 consumed -> 2 produced across 2 reaction(s).');
step2Section(fid,'EQ. BLOCK 2: F-LINKED I REMOVAL');
savedReportReaction(fid,'r_I_linear_removal',5,scaffold,ctx,r);
savedReportReaction(fid,'r_T_F',2,scaffold,ctx,r);
step2Section(fid,'EQ. BLOCK 3: I PAIR LOSS');
savedReportReaction(fid,'r_I_quadratic_removal',6,scaffold,ctx,r);
report(fid,'  I loss per primitive quadratic event: 2; exact formal 2I->I=0; quadratic kinetics unverified.');

if showOutput
    assert(~isempty(neuron)&&~isempty(output)&&ctx.ids(output.start)==string(N.NeuronOutputID), ...
        'Anderson:Report','The printed output block must start at the selected m_Nd_1.');
    step2Section(fid,'COUNTER AND ONE CONSUMING NEURON');
    report(fid,sprintf('  Saved counter %d and neuron %d.',cid,N.NeuronID));
    printReportPath(fid,counter.path,["r_c","r_cr"],ctx,r);
    printReportPath(fid,neuron.path,nRoles,ctx,r);
    step2Section(fid,'OUTPUT BLOCK: m_Nd_1 TO REDUCED GLUTATHIONE');
    printInterfaceBlock(fid,output,"r_GSH",ctx,r,true);
end
if complete
    report(fid,'STATUS: complete structural rate-lookup record. Kinetic constants remain unverified.');
else
    report(fid,'STATUS: partial structural rate-lookup record. Kinetic constants remain unverified.');
end
end


function [trace,signals,roles]=labelConversions(trace,input,prefixM,prefixR)
% Preserve endpoint/sink roles and number only the extra internal steps.
n=numel(trace)-1;
if prefixM=="m_N"
    signals=[input "m_Nf_1" numberedLabels("m_Nmid_1_",n-2) "m_Nd_1"];
    roles=["r_Nf_1" numberedLabels("r_Nmid_1_",n-2) "r_Nd_1" "r_Nr_1"];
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


function savedReportReaction(fid,role,k,scaffold,ctx,r)
[found,j]=ismember(scaffold.ReactionID(k),ctx.names);
assert(found&&scaffold.UsedInSingleMembrane(k),'Anderson:Report','Invalid saved report reaction.');
step2PrintReaction(fid,role,j,scaffold.Direction(k),r);
end


function [ec,source,reference]=reportEC(j,ctx)
model=ctx.model;
[modelCodes,fields]=modelECTokens(model,j);
sbml=completeECTokens(ctx.sbmlEC(j));
if ~isempty(sbml),fields(end+1,1)="SBML reaction annotation";end
codes=unique([sbml;modelCodes],'stable');
ec=joinText(codes,'; ');source=joinText(fields,'; ');reference="";
if ec~=""
    reference="model reaction "+string(model.rxns{j});
    return;
end
% Resolve the two output enzymes against exact native identities and the
% projected net reaction, including substrates and stoichiometry.
n=ctx.P(:,j)-ctx.R(:,j);
switch string(model.rxns{j})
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


function G=buildInterfaceGraph(ctx)
rows=cell(numel(ctx.rx),1);
for o=reshape(find(ctx.known),1,[])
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


function [routes,coverage]=searchBlock0(camp,amp,targets,scope,ctx,motif,G,cfg)
targets=unique(targets);
routes=emptyInterfaceRoutes();audit=cell(numel(targets),10);
for k=1:numel(targets)
    target=targets(k);
    if k==1||mod(k,25)==0||k==numel(targets)
        fprintf('Block 0 | target %d/%d | %s.\n',k,numel(targets),ctx.ids(target));
    end
    strict=interfaceMask(camp,target,[],ctx,motif);
    diagnostic=interfaceMask(camp,target,amp,ctx,motif);
    lower=reverseDistances(target,strict,G);
    [paths,sc]=findInterfaceRoutes(camp,target,diagnostic,ctx,motif,G,cfg);
    routes=[routes paths]; %#ok<AGROW>
    audit(k,:)={ctx.ids(camp),ctx.ids(target),scope,lower(camp), ...
        sc.distance,numel(paths),nnz(arrayfun(@(p)isempty(p.overlap),paths)), ...
        sc.tests,sc.unresolved,sc.capped};
end
coverage=interfaceCoverage(audit);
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


function [routes,sc]=findInterfaceRoutes(start,target,allowed,ctx,motif,G,cfg)
% Shortest-first simple connector paths. Positive multipliers are checked
% on full stoichiometry before any path counts as a route.
routes=emptyInterfaceRoutes();
distance=reverseDistances(target,allowed,G);
sc=struct('distance',distance(start),'tests',0,'unresolved',0,'capped',false);
if start==target||distance(start)>cfg.maxSteps,return;end
queue=struct('path',[],'trace',start);head=1;expansions=0;
seen=containers.Map('KeyType','char','ValueType','logical');
while head<=numel(queue)
    state=queue(head);head=head+1;
    node=state.trace(end);depth=numel(state.path);
    for k=reshape(G.from{node},1,[])
        v=G.edges(k,2);o=G.edges(k,3);
        if ~allowed(o)||depth+1+distance(v)>cfg.maxSteps ...
                ||ismember(v,state.trace)||ismember(ctx.rx(o),ctx.rx(state.path)),continue;end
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


function T=linkFastRails(routes,rails,ctx)
rows=cell(0,6);
for k=1:numel(routes)
    a=routes(k);rx=ctx.rx(a.path);
    for j=reshape(find([rails.input]==a.target),1,[])
        rail=rails(j);
        if any(ismember(rx,ctx.rx(rail.path))) ...
                ||~isempty(setdiff(intersect(a.parts,rail.parts),a.target)),continue;end
        rows(end+1,:)={k,rail.id,ctx.ids(a.target),numel(rail.path), ...
            isempty(a.overlap),"F_arm_only"}; %#ok<AGROW>
    end
end
T=cellTable(rows,{'Block0RouteID','FastRailID','Candidate_m_in','FastArmReactionsWithSink', ...
    'AndersonIsolationPassed','LinkScope'}, {'double','double','string','double','logical','string'});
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
report(fid,char(role));report(fid,['  ID: ' model.rxns{j}]);report(fid,['  Name: ' model.rxnNames{j}]);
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
report(fid,['  GPR: ' char(gpr)]);report(fid,['  Resolved genes: ' char(genes)]);report(fid,'');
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


function writeBundledDownstream(folder)
% Completed Stage 5 and Stage 6 reports from the motif 151 continuation.
writeSnapshotCSV(folder, '05_Counter_Candidates.csv', {
    'CounterID,I_ID,C_ID,FormationReactionID,FormationDirection,FormationEquation,FormationPrimitiveScale,C_GainPerPrimitiveEvent,LeakReactionID,LeakDirection,LeakEquation,HasIndependentLeak'
    '1,coa[in],gdp[in],ITCOAL1m,1,coa[in] + gtp[in] + itacon[in] -> gdp[in] + itaccoa[in] + pi[in],1,1,RNDR2,1,gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in],1'
    '2,coa[in],gdp[in],ITCOAL1m,1,coa[in] + gtp[in] + itacon[in] -> gdp[in] + itaccoa[in] + pi[in],1,1,GK1,-1,adp[in] + gdp[in] -> atp[in] + gmp[in],1'
    '3,coa[in],itaccoa[in],ITCOAL1m,1,coa[in] + gtp[in] + itacon[in] -> gdp[in] + itaccoa[in] + pi[in],1,1,CITMCOAHm,1,h2o[in] + itaccoa[in] -> citmcoa_L[in],1'
    '4,coa[in],itaccoa[in],ITCOALm,1,atp[in] + coa[in] + itacon[in] -> adp[in] + itaccoa[in] + pi[in],1,1,CITMCOAHm,1,h2o[in] + itaccoa[in] -> citmcoa_L[in],1'
    '5,coa[in],mescoa[in],MECOALm,1,atp[in] + coa[in] + mescon[in] -> adp[in] + mescoa[in] + pi[in],1,1,MGACONm,-1,h2o[in] + mescoa[in] -> citmcoa_L[in],1'
    '6,coa[in],gdp[in],MECOAS1m,1,coa[in] + gtp[in] + mescon[in] -> gdp[in] + mescoa[in] + pi[in],1,1,RNDR2,1,gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in],1'
    '7,coa[in],gdp[in],MECOAS1m,1,coa[in] + gtp[in] + mescon[in] -> gdp[in] + mescoa[in] + pi[in],1,1,GK1,-1,adp[in] + gdp[in] -> atp[in] + gmp[in],1'
    '8,coa[in],mescoa[in],MECOAS1m,1,coa[in] + gtp[in] + mescon[in] -> gdp[in] + mescoa[in] + pi[in],1,1,MGACONm,-1,h2o[in] + mescoa[in] -> citmcoa_L[in],1'
    '9,coa[in],hmgcoa[in],r0488,1,coa[in] + mev_R[in] + 2 nadp[in] -> 2 h[in] + hmgcoa[in] + 2 nadph[in],1,1,MGCHrm,-1,hmgcoa[in] -> 3mgcoa[in] + h2o[in],1'
    '10,coa[in],gdp[in],SUCOAS1m,1,coa[in] + gtp[in] + succ[in] -> gdp[in] + pi[in] + succoa[in],1,1,RNDR2,1,gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in],1'
    '11,coa[in],gdp[in],SUCOAS1m,1,coa[in] + gtp[in] + succ[in] -> gdp[in] + pi[in] + succoa[in],1,1,GK1,-1,adp[in] + gdp[in] -> atp[in] + gmp[in],1'
    '12,coa[in],succoa[in],SUCOAS1m,1,coa[in] + gtp[in] + succ[in] -> gdp[in] + pi[in] + succoa[in],1,1,MMMm,-1,succoa[in] -> mmcoa_R[in],1'
    '13,coa[in],succoa[in],SUCOASm,1,atp[in] + coa[in] + succ[in] -> adp[in] + pi[in] + succoa[in],1,1,MMMm,-1,succoa[in] -> mmcoa_R[in],1'
    '14,coa[in],sphings[in],HMR_0758,1,coa[in] + crm_hs[in] + h[in] -> HC02048[in] + sphings[in],1,1,HMR_0912,1,sphings[in] + udpgal[in] -> C01747[in] + h[in] + udp[in],1'
    '15,coa[in],nrvnccoa[in],RE3237C,-1,coa[in] + h[in] + nrvnc[in] -> h2o[in] + nrvnccoa[in],1,1,RE3236C,-1,nadp[in] + nrvnccoa[in] -> CE5158[in] + h[in] + nadph[in],1'
    '16,coa[in],CE5151[in],RE3238C,-1,CE2510[in] + coa[in] + h[in] -> CE5151[in] + h2o[in],1,1,RE3229C,-1,CE5151[in] + nadp[in] -> CE5150[in] + h[in] + nadph[in],1'
    '17,coa[in],CE5155[in],RE3239C,-1,coa[in] + doco13ac[in] + h[in] -> CE5155[in] + h2o[in],1,1,RE3232C,-1,CE5155[in] + nadp[in] -> CE5154[in] + h[in] + nadph[in],1'
    '18,coa[in],odecoa[in],RE3245C,-1,coa[in] + h[in] + ocdcea[in] -> h2o[in] + odecoa[in],1,1,RE3244C,-1,nadp[in] + odecoa[in] -> CE5162[in] + h[in] + nadph[in],1'
    '19,coa[in],mmcoa_S[in],r0571,-1,HC00900[in] + coa[in] + h[in] -> h2o[in] + mmcoa_S[in],1,1,MMEm,-1,mmcoa_S[in] -> mmcoa_R[in],1'
});
writeSnapshotCSV(folder, '06_Neuron_Candidates.csv', {
    'NeuronID,CounterID,InputC_ID,NeuronOutputID,ConversionCount,ConversionReactionIDs,ConversionDirections,MetabolitePath,ConversionEquations,OutputRemovalReactionID,OutputRemovalDirection,OutputRemovalEquation'
    '1,2,gdp[in],cmp[in],2,RNDR2;CYTK10,1;-1,gdp[in] -> dgdp[in] -> cmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | cdp[in] + dgdp[in] -> cmp[in] + dgtp[in],NTD4,1,cmp[in] + h2o[in] -> cytd[in] + pi[in]'
    '2,2,gdp[in],cmp[in],2,RNDR2;CYTK10,1;-1,gdp[in] -> dgdp[in] -> cmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | cdp[in] + dgdp[in] -> cmp[in] + dgtp[in],CDIPTr,-1,cmp[in] + h[in] + pail_hs[in] -> cdpdag_hs[in] + inost[in]'
    '3,2,gdp[in],dcmp[in],2,RNDR2;CYTK11,1;-1,gdp[in] -> dgdp[in] -> dcmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in],DCMPDA,1,dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in]'
    '4,2,gdp[in],dcmp[in],2,RNDR2;CYTK11,1;-1,gdp[in] -> dgdp[in] -> dcmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in],NTD3,1,dcmp[in] + h2o[in] -> dcyt[in] + pi[in]'
    '5,2,gdp[in],dgmp[in],2,RNDR2;DGK2m,1;-1,gdp[in] -> dgdp[in] -> dgmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in],NTD8,1,dgmp[in] + h2o[in] -> dgsn[in] + pi[in]'
    '6,2,gdp[in],ump[in],2,RNDR2;UMPK7,1;-1,gdp[in] -> dgdp[in] -> ump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in],NTD2,1,h2o[in] + ump[in] -> pi[in] + uri[in]'
    '7,2,gdp[in],ump[in],2,RNDR2;UMPK7,1;-1,gdp[in] -> dgdp[in] -> ump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in],r1156,-1,dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in]'
    '8,2,gdp[in],dump[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],TMDS,1,dump[in] + mlthf[in] -> dhf[in] + dtmp[in]'
    '9,2,gdp[in],dump[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],URIDK3,1,atp[in] + dump[in] -> adp[in] + dudp[in]'
    '10,2,gdp[in],dump[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],NTD1,1,dump[in] + h2o[in] -> duri[in] + pi[in]'
    '11,2,gdp[in],nh4[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],GLUDym,-1,akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in]'
    '12,2,gdp[in],nh4[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],r0527,-1,nh4[in] + nicrnt[in] -> h2o[in] + nmn[in]'
    '13,2,gdp[in],nh4[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],r1384,-1,nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in]'
    '14,2,gdp[in],dgsn[in],3,RNDR2;DGK2m;NTD8,1;-1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in],PUNP4,1,dgsn[in] + pi[in] -> 2dr1p[in] + gua[in]'
    '15,2,gdp[in],uri[in],3,RNDR2;UMPK7;NTD2,1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in],PYNP2r,1,pi[in] + uri[in] -> r1p[in] + ura[in]'
    '16,2,gdp[in],dutp[in],3,RNDR2;UMPK7;r1156,1;-1;-1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in],DUTPDPm,1,dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in]'
    '17,2,gdp[in],uri[in],3,RNDR2;UMPK7;r1156,1;-1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in],PYNP2r,1,pi[in] + uri[in] -> r1p[in] + ura[in]'
    '18,2,gdp[in],dhf[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],r0226,1,dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in]'
    '19,2,gdp[in],dtmp[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],DTMPK,1,atp[in] + dtmp[in] -> adp[in] + dtdp[in]'
    '20,2,gdp[in],dtmp[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],NTD5,1,dtmp[in] + h2o[in] -> pi[in] + thymd[in]'
    '21,2,gdp[in],dtmp[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],RE0452M,1,datp[in] + dtmp[in] -> dadp[in] + dtdp[in]'
    '22,2,gdp[in],dudp[in],4,RNDR2;CYTK11;DCMPDA;URIDK3,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in],NDPK6,1,atp[in] + dudp[in] -> adp[in] + dutp[in]'
    '23,2,gdp[in],dudp[in],4,RNDR2;CYTK11;DCMPDA;URIDK3,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in],NDPK6m,1,atp[in] + dudp[in] -> adp[in] + dutp[in]'
    '24,2,gdp[in],dudp[in],4,RNDR2;CYTK11;DCMPDA;URIDK3,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in],r1156,-1,dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in]'
    '25,2,gdp[in],glu_L[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> glu_L[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],GGT6,1,glu_L[in] + leuktrE4[in] -> h2o[in] + leuktrF4[in]'
    '26,2,gdp[in],glu_L[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> glu_L[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],GLU5Km,1,atp[in] + glu_L[in] -> adp[in] + glu5p[in]'
    '27,2,gdp[in],glu_L[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> glu_L[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],r0641,-1,glu_L[in] + leuktrD4[in] -> h2o[in] + leuktrC4[in]'
    '28,2,gdp[in],nadp[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '29,2,gdp[in],gsn[in],4,RNDR2;CYTK11;DCMPDA;r1384,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> gsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in],PUNP3,1,gsn[in] + pi[in] -> gua[in] + r1p[in]'
    '30,2,gdp[in],2dr1p[in],4,RNDR2;DGK2m;NTD8;PUNP4,1;-1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in],r0570,1,2dr1p[in] -> 2dr5p[in]'
    '31,2,gdp[in],2dr1p[in],4,RNDR2;DGK2m;NTD8;PUNP4,1;-1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in],2DR1PP,1,2dr1p[in] + h2o[in] -> drib[in] + pi[in]'
    '32,2,gdp[in],2dr1p[in],4,RNDR2;DGK2m;NTD8;PUNP4,1;-1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in],TMDPP,-1,2dr1p[in] + thym[in] -> pi[in] + thymd[in]'
    '33,2,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],NP1,1,h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in]'
    '34,2,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PPM,1,r1p[in] -> r5p[in]'
    '35,2,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '36,2,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP1,-1,ade[in] + r1p[in] -> adn[in] + pi[in]'
    '37,2,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP7,-1,r1p[in] + xan[in] -> pi[in] + xtsn[in]'
    '38,2,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP3,-1,gua[in] + r1p[in] -> gsn[in] + pi[in]'
    '39,2,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP5,-1,hxan[in] + r1p[in] -> ins[in] + pi[in]'
    '40,2,gdp[in],ura[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],DURAD,-1,h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in]'
    '41,2,gdp[in],dump[in],4,RNDR2;UMPK7;r1156;DUTPDPm,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in],TMDS,1,dump[in] + mlthf[in] -> dhf[in] + dtmp[in]'
    '42,2,gdp[in],dump[in],4,RNDR2;UMPK7;r1156;DUTPDPm,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in],NTD1,1,dump[in] + h2o[in] -> duri[in] + pi[in]'
    '43,2,gdp[in],dump[in],4,RNDR2;UMPK7;r1156;DUTPDPm,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in],DCMPDA,-1,dump[in] + nh4[in] -> dcmp[in] + h2o[in] + h[in]'
    '44,2,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],NP1,1,h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in]'
    '45,2,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PPM,1,r1p[in] -> r5p[in]'
    '46,2,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '47,2,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP1,-1,ade[in] + r1p[in] -> adn[in] + pi[in]'
    '48,2,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP7,-1,r1p[in] + xan[in] -> pi[in] + xtsn[in]'
    '49,2,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP3,-1,gua[in] + r1p[in] -> gsn[in] + pi[in]'
    '50,2,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP5,-1,hxan[in] + r1p[in] -> ins[in] + pi[in]'
    '51,2,gdp[in],ura[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],DURAD,-1,h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in]'
    '52,2,gdp[in],nadp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '53,2,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],FTHFL,1,atp[in] + for[in] + thf[in] -> 10fthf[in] + adp[in] + pi[in]'
    '54,2,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],FTHFLm,1,atp[in] + for[in] + thf[in] -> 10fthf[in] + adp[in] + pi[in]'
    '55,2,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],AICART,-1,fprica[in] + thf[in] -> 10fthf[in] + aicar[in]'
    '56,2,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],GARFT,-1,fgam[in] + h[in] + thf[in] -> 10fthf[in] + gar[in]'
    '57,2,gdp[in],dtdp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;DTMPK,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | atp[in] + dtmp[in] -> adp[in] + dtdp[in],NDPK4,1,atp[in] + dtdp[in] -> adp[in] + dttp[in]'
    '58,2,gdp[in],dtdp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;DTMPK,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | atp[in] + dtmp[in] -> adp[in] + dtdp[in],RE0453C,1,datp[in] + dtdp[in] -> dadp[in] + dttp[in]'
    '59,2,gdp[in],thymd[in],5,RNDR2;CYTK11;DCMPDA;TMDS;NTD5,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> thymd[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dtmp[in] + h2o[in] -> pi[in] + thymd[in],TMDPP,1,pi[in] + thymd[in] -> 2dr1p[in] + thym[in]'
    '60,2,gdp[in],dadp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;RE0452M,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | datp[in] + dtmp[in] -> dadp[in] + dtdp[in],r0345,-1,adp[in] + dadp[in] -> atp[in] + damp[in]'
    '61,2,gdp[in],dtdp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;RE0452M,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | datp[in] + dtmp[in] -> dadp[in] + dtdp[in],NDPK4,1,atp[in] + dtdp[in] -> adp[in] + dttp[in]'
    '62,2,gdp[in],uri[in],5,RNDR2;CYTK11;DCMPDA;URIDK3;r1156,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in] -> uri[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in],PYNP2r,1,pi[in] + uri[in] -> r1p[in] + ura[in]'
    '63,2,gdp[in],ncam[in],5,RNDR2;CYTK11;DCMPDA;GLUDym;NADPN,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],NMNS,1,h[in] + ncam[in] + prpp[in] -> nmn[in] + ppi[in]'
    '64,2,gdp[in],ncam[in],5,RNDR2;CYTK11;DCMPDA;GLUDym;NADPN,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '65,2,gdp[in],r1p[in],5,RNDR2;CYTK11;DCMPDA;r1384;PUNP3,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> gsn[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in] | gsn[in] + pi[in] -> gua[in] + r1p[in],PPM,1,r1p[in] -> r5p[in]'
    '66,2,gdp[in],r1p[in],5,RNDR2;CYTK11;DCMPDA;r1384;PUNP3,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> gsn[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in] | gsn[in] + pi[in] -> gua[in] + r1p[in],PYNP2r,-1,r1p[in] + ura[in] -> pi[in] + uri[in]'
    '67,2,gdp[in],2dr5p[in],5,RNDR2;DGK2m;NTD8;PUNP4;r0570,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in] -> 2dr5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in] | 2dr1p[in] -> 2dr5p[in],DRPA,1,2dr5p[in] -> acald[in] + g3p[in]'
    '68,2,gdp[in],drib[in],5,RNDR2;DGK2m;NTD8;PUNP4;2DR1PP,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in] -> drib[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in] | 2dr1p[in] + h2o[in] -> drib[in] + pi[in],DRBK,1,atp[in] + drib[in] -> 2dr5p[in] + adp[in] + h[in]'
    '69,2,gdp[in],nicrns[in],5,RNDR2;UMPK7;NTD2;PYNP2r;NP1,1;-1;1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> nicrns[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in],NICRNS,1,atp[in] + nicrns[in] -> adp[in] + h[in] + nicrnt[in]'
    '70,2,gdp[in],r5p[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PPM,1;-1;1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],RPI,1,r5p[in] -> ru5p_D[in]'
    '71,2,gdp[in],r5p[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PPM,1;-1;1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],TKT1,1,r5p[in] + xu5p_D[in] -> g3p[in] + s7p[in]'
    '72,2,gdp[in],rnam[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PNP,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> rnam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in],RNMK,1,atp[in] + rnam[in] -> adp[in] + h[in] + nmn[in]'
    '73,2,gdp[in],adn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP1,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],ADA,1,adn[in] + h2o[in] + h[in] -> ins[in] + nh4[in]'
    '74,2,gdp[in],adn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP1,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],AHC,-1,adn[in] + hcys_L[in] -> ahcys[in] + h2o[in]'
    '75,2,gdp[in],xtsn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP7,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> xtsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] + xan[in] -> pi[in] + xtsn[in],r1384,-1,nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in]'
    '76,2,gdp[in],gsn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP3,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> gsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | gua[in] + r1p[in] -> gsn[in] + pi[in],r1384,1,gsn[in] + h2o[in] + h[in] -> nh4[in] + xtsn[in]'
    '77,2,gdp[in],56dura[in],5,RNDR2;UMPK7;NTD2;PYNP2r;DURAD,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> 56dura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],DHPM1,1,56dura[in] + h2o[in] -> cala[in] + h[in]'
    '78,2,gdp[in],nadp[in],5,RNDR2;UMPK7;NTD2;PYNP2r;DURAD,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '79,2,gdp[in],dhf[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dhf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],r0226,1,dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in]'
    '80,2,gdp[in],dtmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],DTMPK,1,atp[in] + dtmp[in] -> adp[in] + dtdp[in]'
    '81,2,gdp[in],dtmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],NTD5,1,dtmp[in] + h2o[in] -> pi[in] + thymd[in]'
    '82,2,gdp[in],dtmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],RE0452M,1,datp[in] + dtmp[in] -> dadp[in] + dtdp[in]'
    '83,2,gdp[in],dcmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;DCMPDA,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dcmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + nh4[in] -> dcmp[in] + h2o[in] + h[in],NTD3,1,dcmp[in] + h2o[in] -> dcyt[in] + pi[in]'
    '84,2,gdp[in],nicrns[in],5,RNDR2;UMPK7;r1156;PYNP2r;NP1,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> nicrns[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in],NICRNS,1,atp[in] + nicrns[in] -> adp[in] + h[in] + nicrnt[in]'
    '85,2,gdp[in],r5p[in],5,RNDR2;UMPK7;r1156;PYNP2r;PPM,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],RPI,1,r5p[in] -> ru5p_D[in]'
    '86,2,gdp[in],r5p[in],5,RNDR2;UMPK7;r1156;PYNP2r;PPM,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],TKT1,1,r5p[in] + xu5p_D[in] -> g3p[in] + s7p[in]'
    '87,2,gdp[in],rnam[in],5,RNDR2;UMPK7;r1156;PYNP2r;PNP,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> rnam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in],RNMK,1,atp[in] + rnam[in] -> adp[in] + h[in] + nmn[in]'
    '88,2,gdp[in],adn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP1,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],ADA,1,adn[in] + h2o[in] + h[in] -> ins[in] + nh4[in]'
    '89,2,gdp[in],adn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP1,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],AHC,-1,adn[in] + hcys_L[in] -> ahcys[in] + h2o[in]'
    '90,2,gdp[in],xtsn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP7,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> xtsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] + xan[in] -> pi[in] + xtsn[in],r1384,-1,nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in]'
    '91,2,gdp[in],gsn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP3,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> gsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | gua[in] + r1p[in] -> gsn[in] + pi[in],r1384,1,gsn[in] + h2o[in] + h[in] -> nh4[in] + xtsn[in]'
    '92,2,gdp[in],56dura[in],5,RNDR2;UMPK7;r1156;PYNP2r;DURAD,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> 56dura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],DHPM1,1,56dura[in] + h2o[in] -> cala[in] + h[in]'
    '93,2,gdp[in],nadp[in],5,RNDR2;UMPK7;r1156;PYNP2r;DURAD,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '94,2,gdp[in],ncam[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;NADPN,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],NMNS,1,h[in] + ncam[in] + prpp[in] -> nmn[in] + ppi[in]'
    '95,2,gdp[in],ncam[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;NADPN,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '96,2,gdp[in],10fthf[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;AICART,1;-1;1;1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in] -> 10fthf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | fprica[in] + thf[in] -> 10fthf[in] + aicar[in],MTHFC,-1,10fthf[in] + h[in] -> h2o[in] + methf[in]'
    '97,2,gdp[in],10fthf[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;GARFT,1;-1;1;1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in] -> 10fthf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | fgam[in] + h[in] + thf[in] -> 10fthf[in] + gar[in],MTHFC,-1,10fthf[in] + h[in] -> h2o[in] + methf[in]'
    '98,2,gdp[in],dadp[in],6,RNDR2;CYTK11;DCMPDA;TMDS;DTMPK;RE0453C,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in] -> dadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | atp[in] + dtmp[in] -> adp[in] + dtdp[in] | datp[in] + dtdp[in] -> dadp[in] + dttp[in],r0345,-1,adp[in] + dadp[in] -> atp[in] + damp[in]'
    '99,2,gdp[in],2dr1p[in],6,RNDR2;CYTK11;DCMPDA;TMDS;NTD5;TMDPP,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> thymd[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dtmp[in] + h2o[in] -> pi[in] + thymd[in] | pi[in] + thymd[in] -> 2dr1p[in] + thym[in],r0570,1,2dr1p[in] -> 2dr5p[in]'
    '100,2,gdp[in],2dr1p[in],6,RNDR2;CYTK11;DCMPDA;TMDS;NTD5;TMDPP,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> thymd[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dtmp[in] + h2o[in] -> pi[in] + thymd[in] | pi[in] + thymd[in] -> 2dr1p[in] + thym[in],2DR1PP,1,2dr1p[in] + h2o[in] -> drib[in] + pi[in]'
    '101,7,gdp[in],cmp[in],2,RNDR2;CYTK10,1;-1,gdp[in] -> dgdp[in] -> cmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | cdp[in] + dgdp[in] -> cmp[in] + dgtp[in],NTD4,1,cmp[in] + h2o[in] -> cytd[in] + pi[in]'
    '102,7,gdp[in],cmp[in],2,RNDR2;CYTK10,1;-1,gdp[in] -> dgdp[in] -> cmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | cdp[in] + dgdp[in] -> cmp[in] + dgtp[in],CDIPTr,-1,cmp[in] + h[in] + pail_hs[in] -> cdpdag_hs[in] + inost[in]'
    '103,7,gdp[in],dcmp[in],2,RNDR2;CYTK11,1;-1,gdp[in] -> dgdp[in] -> dcmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in],DCMPDA,1,dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in]'
    '104,7,gdp[in],dcmp[in],2,RNDR2;CYTK11,1;-1,gdp[in] -> dgdp[in] -> dcmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in],NTD3,1,dcmp[in] + h2o[in] -> dcyt[in] + pi[in]'
    '105,7,gdp[in],dgmp[in],2,RNDR2;DGK2m,1;-1,gdp[in] -> dgdp[in] -> dgmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in],NTD8,1,dgmp[in] + h2o[in] -> dgsn[in] + pi[in]'
    '106,7,gdp[in],ump[in],2,RNDR2;UMPK7,1;-1,gdp[in] -> dgdp[in] -> ump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in],NTD2,1,h2o[in] + ump[in] -> pi[in] + uri[in]'
    '107,7,gdp[in],ump[in],2,RNDR2;UMPK7,1;-1,gdp[in] -> dgdp[in] -> ump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in],r1156,-1,dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in]'
    '108,7,gdp[in],dump[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],TMDS,1,dump[in] + mlthf[in] -> dhf[in] + dtmp[in]'
    '109,7,gdp[in],dump[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],URIDK3,1,atp[in] + dump[in] -> adp[in] + dudp[in]'
    '110,7,gdp[in],dump[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],NTD1,1,dump[in] + h2o[in] -> duri[in] + pi[in]'
    '111,7,gdp[in],nh4[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],GLUDym,-1,akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in]'
    '112,7,gdp[in],nh4[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],r0527,-1,nh4[in] + nicrnt[in] -> h2o[in] + nmn[in]'
    '113,7,gdp[in],nh4[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],r1384,-1,nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in]'
    '114,7,gdp[in],dgsn[in],3,RNDR2;DGK2m;NTD8,1;-1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in],PUNP4,1,dgsn[in] + pi[in] -> 2dr1p[in] + gua[in]'
    '115,7,gdp[in],uri[in],3,RNDR2;UMPK7;NTD2,1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in],PYNP2r,1,pi[in] + uri[in] -> r1p[in] + ura[in]'
    '116,7,gdp[in],dutp[in],3,RNDR2;UMPK7;r1156,1;-1;-1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in],DUTPDPm,1,dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in]'
    '117,7,gdp[in],uri[in],3,RNDR2;UMPK7;r1156,1;-1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in],PYNP2r,1,pi[in] + uri[in] -> r1p[in] + ura[in]'
    '118,7,gdp[in],dhf[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],r0226,1,dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in]'
    '119,7,gdp[in],dtmp[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],DTMPK,1,atp[in] + dtmp[in] -> adp[in] + dtdp[in]'
    '120,7,gdp[in],dtmp[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],NTD5,1,dtmp[in] + h2o[in] -> pi[in] + thymd[in]'
    '121,7,gdp[in],dtmp[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],RE0452M,1,datp[in] + dtmp[in] -> dadp[in] + dtdp[in]'
    '122,7,gdp[in],dudp[in],4,RNDR2;CYTK11;DCMPDA;URIDK3,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in],NDPK6,1,atp[in] + dudp[in] -> adp[in] + dutp[in]'
    '123,7,gdp[in],dudp[in],4,RNDR2;CYTK11;DCMPDA;URIDK3,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in],NDPK6m,1,atp[in] + dudp[in] -> adp[in] + dutp[in]'
    '124,7,gdp[in],dudp[in],4,RNDR2;CYTK11;DCMPDA;URIDK3,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in],r1156,-1,dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in]'
    '125,7,gdp[in],glu_L[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> glu_L[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],GGT6,1,glu_L[in] + leuktrE4[in] -> h2o[in] + leuktrF4[in]'
    '126,7,gdp[in],glu_L[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> glu_L[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],GLU5Km,1,atp[in] + glu_L[in] -> adp[in] + glu5p[in]'
    '127,7,gdp[in],glu_L[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> glu_L[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],r0641,-1,glu_L[in] + leuktrD4[in] -> h2o[in] + leuktrC4[in]'
    '128,7,gdp[in],nadp[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '129,7,gdp[in],gsn[in],4,RNDR2;CYTK11;DCMPDA;r1384,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> gsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in],PUNP3,1,gsn[in] + pi[in] -> gua[in] + r1p[in]'
    '130,7,gdp[in],2dr1p[in],4,RNDR2;DGK2m;NTD8;PUNP4,1;-1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in],r0570,1,2dr1p[in] -> 2dr5p[in]'
    '131,7,gdp[in],2dr1p[in],4,RNDR2;DGK2m;NTD8;PUNP4,1;-1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in],2DR1PP,1,2dr1p[in] + h2o[in] -> drib[in] + pi[in]'
    '132,7,gdp[in],2dr1p[in],4,RNDR2;DGK2m;NTD8;PUNP4,1;-1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in],TMDPP,-1,2dr1p[in] + thym[in] -> pi[in] + thymd[in]'
    '133,7,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],NP1,1,h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in]'
    '134,7,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PPM,1,r1p[in] -> r5p[in]'
    '135,7,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '136,7,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP1,-1,ade[in] + r1p[in] -> adn[in] + pi[in]'
    '137,7,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP7,-1,r1p[in] + xan[in] -> pi[in] + xtsn[in]'
    '138,7,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP3,-1,gua[in] + r1p[in] -> gsn[in] + pi[in]'
    '139,7,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP5,-1,hxan[in] + r1p[in] -> ins[in] + pi[in]'
    '140,7,gdp[in],ura[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],DURAD,-1,h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in]'
    '141,7,gdp[in],dump[in],4,RNDR2;UMPK7;r1156;DUTPDPm,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in],TMDS,1,dump[in] + mlthf[in] -> dhf[in] + dtmp[in]'
    '142,7,gdp[in],dump[in],4,RNDR2;UMPK7;r1156;DUTPDPm,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in],NTD1,1,dump[in] + h2o[in] -> duri[in] + pi[in]'
    '143,7,gdp[in],dump[in],4,RNDR2;UMPK7;r1156;DUTPDPm,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in],DCMPDA,-1,dump[in] + nh4[in] -> dcmp[in] + h2o[in] + h[in]'
    '144,7,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],NP1,1,h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in]'
    '145,7,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PPM,1,r1p[in] -> r5p[in]'
    '146,7,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '147,7,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP1,-1,ade[in] + r1p[in] -> adn[in] + pi[in]'
    '148,7,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP7,-1,r1p[in] + xan[in] -> pi[in] + xtsn[in]'
    '149,7,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP3,-1,gua[in] + r1p[in] -> gsn[in] + pi[in]'
    '150,7,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP5,-1,hxan[in] + r1p[in] -> ins[in] + pi[in]'
    '151,7,gdp[in],ura[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],DURAD,-1,h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in]'
    '152,7,gdp[in],nadp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '153,7,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],FTHFL,1,atp[in] + for[in] + thf[in] -> 10fthf[in] + adp[in] + pi[in]'
    '154,7,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],FTHFLm,1,atp[in] + for[in] + thf[in] -> 10fthf[in] + adp[in] + pi[in]'
    '155,7,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],AICART,-1,fprica[in] + thf[in] -> 10fthf[in] + aicar[in]'
    '156,7,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],GARFT,-1,fgam[in] + h[in] + thf[in] -> 10fthf[in] + gar[in]'
    '157,7,gdp[in],dtdp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;DTMPK,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | atp[in] + dtmp[in] -> adp[in] + dtdp[in],NDPK4,1,atp[in] + dtdp[in] -> adp[in] + dttp[in]'
    '158,7,gdp[in],dtdp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;DTMPK,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | atp[in] + dtmp[in] -> adp[in] + dtdp[in],RE0453C,1,datp[in] + dtdp[in] -> dadp[in] + dttp[in]'
    '159,7,gdp[in],thymd[in],5,RNDR2;CYTK11;DCMPDA;TMDS;NTD5,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> thymd[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dtmp[in] + h2o[in] -> pi[in] + thymd[in],TMDPP,1,pi[in] + thymd[in] -> 2dr1p[in] + thym[in]'
    '160,7,gdp[in],dadp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;RE0452M,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | datp[in] + dtmp[in] -> dadp[in] + dtdp[in],r0345,-1,adp[in] + dadp[in] -> atp[in] + damp[in]'
    '161,7,gdp[in],dtdp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;RE0452M,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | datp[in] + dtmp[in] -> dadp[in] + dtdp[in],NDPK4,1,atp[in] + dtdp[in] -> adp[in] + dttp[in]'
    '162,7,gdp[in],uri[in],5,RNDR2;CYTK11;DCMPDA;URIDK3;r1156,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in] -> uri[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in],PYNP2r,1,pi[in] + uri[in] -> r1p[in] + ura[in]'
    '163,7,gdp[in],ncam[in],5,RNDR2;CYTK11;DCMPDA;GLUDym;NADPN,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],NMNS,1,h[in] + ncam[in] + prpp[in] -> nmn[in] + ppi[in]'
    '164,7,gdp[in],ncam[in],5,RNDR2;CYTK11;DCMPDA;GLUDym;NADPN,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '165,7,gdp[in],r1p[in],5,RNDR2;CYTK11;DCMPDA;r1384;PUNP3,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> gsn[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in] | gsn[in] + pi[in] -> gua[in] + r1p[in],PPM,1,r1p[in] -> r5p[in]'
    '166,7,gdp[in],r1p[in],5,RNDR2;CYTK11;DCMPDA;r1384;PUNP3,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> gsn[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in] | gsn[in] + pi[in] -> gua[in] + r1p[in],PYNP2r,-1,r1p[in] + ura[in] -> pi[in] + uri[in]'
    '167,7,gdp[in],2dr5p[in],5,RNDR2;DGK2m;NTD8;PUNP4;r0570,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in] -> 2dr5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in] | 2dr1p[in] -> 2dr5p[in],DRPA,1,2dr5p[in] -> acald[in] + g3p[in]'
    '168,7,gdp[in],drib[in],5,RNDR2;DGK2m;NTD8;PUNP4;2DR1PP,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in] -> drib[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in] | 2dr1p[in] + h2o[in] -> drib[in] + pi[in],DRBK,1,atp[in] + drib[in] -> 2dr5p[in] + adp[in] + h[in]'
    '169,7,gdp[in],nicrns[in],5,RNDR2;UMPK7;NTD2;PYNP2r;NP1,1;-1;1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> nicrns[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in],NICRNS,1,atp[in] + nicrns[in] -> adp[in] + h[in] + nicrnt[in]'
    '170,7,gdp[in],r5p[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PPM,1;-1;1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],RPI,1,r5p[in] -> ru5p_D[in]'
    '171,7,gdp[in],r5p[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PPM,1;-1;1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],TKT1,1,r5p[in] + xu5p_D[in] -> g3p[in] + s7p[in]'
    '172,7,gdp[in],rnam[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PNP,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> rnam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in],RNMK,1,atp[in] + rnam[in] -> adp[in] + h[in] + nmn[in]'
    '173,7,gdp[in],adn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP1,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],ADA,1,adn[in] + h2o[in] + h[in] -> ins[in] + nh4[in]'
    '174,7,gdp[in],adn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP1,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],AHC,-1,adn[in] + hcys_L[in] -> ahcys[in] + h2o[in]'
    '175,7,gdp[in],xtsn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP7,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> xtsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] + xan[in] -> pi[in] + xtsn[in],r1384,-1,nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in]'
    '176,7,gdp[in],gsn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP3,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> gsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | gua[in] + r1p[in] -> gsn[in] + pi[in],r1384,1,gsn[in] + h2o[in] + h[in] -> nh4[in] + xtsn[in]'
    '177,7,gdp[in],56dura[in],5,RNDR2;UMPK7;NTD2;PYNP2r;DURAD,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> 56dura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],DHPM1,1,56dura[in] + h2o[in] -> cala[in] + h[in]'
    '178,7,gdp[in],nadp[in],5,RNDR2;UMPK7;NTD2;PYNP2r;DURAD,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '179,7,gdp[in],dhf[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dhf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],r0226,1,dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in]'
    '180,7,gdp[in],dtmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],DTMPK,1,atp[in] + dtmp[in] -> adp[in] + dtdp[in]'
    '181,7,gdp[in],dtmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],NTD5,1,dtmp[in] + h2o[in] -> pi[in] + thymd[in]'
    '182,7,gdp[in],dtmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],RE0452M,1,datp[in] + dtmp[in] -> dadp[in] + dtdp[in]'
    '183,7,gdp[in],dcmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;DCMPDA,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dcmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + nh4[in] -> dcmp[in] + h2o[in] + h[in],NTD3,1,dcmp[in] + h2o[in] -> dcyt[in] + pi[in]'
    '184,7,gdp[in],nicrns[in],5,RNDR2;UMPK7;r1156;PYNP2r;NP1,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> nicrns[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in],NICRNS,1,atp[in] + nicrns[in] -> adp[in] + h[in] + nicrnt[in]'
    '185,7,gdp[in],r5p[in],5,RNDR2;UMPK7;r1156;PYNP2r;PPM,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],RPI,1,r5p[in] -> ru5p_D[in]'
    '186,7,gdp[in],r5p[in],5,RNDR2;UMPK7;r1156;PYNP2r;PPM,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],TKT1,1,r5p[in] + xu5p_D[in] -> g3p[in] + s7p[in]'
    '187,7,gdp[in],rnam[in],5,RNDR2;UMPK7;r1156;PYNP2r;PNP,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> rnam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in],RNMK,1,atp[in] + rnam[in] -> adp[in] + h[in] + nmn[in]'
    '188,7,gdp[in],adn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP1,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],ADA,1,adn[in] + h2o[in] + h[in] -> ins[in] + nh4[in]'
    '189,7,gdp[in],adn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP1,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],AHC,-1,adn[in] + hcys_L[in] -> ahcys[in] + h2o[in]'
    '190,7,gdp[in],xtsn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP7,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> xtsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] + xan[in] -> pi[in] + xtsn[in],r1384,-1,nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in]'
    '191,7,gdp[in],gsn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP3,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> gsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | gua[in] + r1p[in] -> gsn[in] + pi[in],r1384,1,gsn[in] + h2o[in] + h[in] -> nh4[in] + xtsn[in]'
    '192,7,gdp[in],56dura[in],5,RNDR2;UMPK7;r1156;PYNP2r;DURAD,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> 56dura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],DHPM1,1,56dura[in] + h2o[in] -> cala[in] + h[in]'
    '193,7,gdp[in],nadp[in],5,RNDR2;UMPK7;r1156;PYNP2r;DURAD,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '194,7,gdp[in],ncam[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;NADPN,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],NMNS,1,h[in] + ncam[in] + prpp[in] -> nmn[in] + ppi[in]'
    '195,7,gdp[in],ncam[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;NADPN,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '196,7,gdp[in],10fthf[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;AICART,1;-1;1;1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in] -> 10fthf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | fprica[in] + thf[in] -> 10fthf[in] + aicar[in],MTHFC,-1,10fthf[in] + h[in] -> h2o[in] + methf[in]'
    '197,7,gdp[in],10fthf[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;GARFT,1;-1;1;1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in] -> 10fthf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | fgam[in] + h[in] + thf[in] -> 10fthf[in] + gar[in],MTHFC,-1,10fthf[in] + h[in] -> h2o[in] + methf[in]'
    '198,7,gdp[in],dadp[in],6,RNDR2;CYTK11;DCMPDA;TMDS;DTMPK;RE0453C,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in] -> dadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | atp[in] + dtmp[in] -> adp[in] + dtdp[in] | datp[in] + dtdp[in] -> dadp[in] + dttp[in],r0345,-1,adp[in] + dadp[in] -> atp[in] + damp[in]'
    '199,7,gdp[in],2dr1p[in],6,RNDR2;CYTK11;DCMPDA;TMDS;NTD5;TMDPP,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> thymd[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dtmp[in] + h2o[in] -> pi[in] + thymd[in] | pi[in] + thymd[in] -> 2dr1p[in] + thym[in],r0570,1,2dr1p[in] -> 2dr5p[in]'
    '200,7,gdp[in],2dr1p[in],6,RNDR2;CYTK11;DCMPDA;TMDS;NTD5;TMDPP,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> thymd[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dtmp[in] + h2o[in] -> pi[in] + thymd[in] | pi[in] + thymd[in] -> 2dr1p[in] + thym[in],2DR1PP,1,2dr1p[in] + h2o[in] -> drib[in] + pi[in]'
    '201,11,gdp[in],cmp[in],2,RNDR2;CYTK10,1;-1,gdp[in] -> dgdp[in] -> cmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | cdp[in] + dgdp[in] -> cmp[in] + dgtp[in],NTD4,1,cmp[in] + h2o[in] -> cytd[in] + pi[in]'
    '202,11,gdp[in],cmp[in],2,RNDR2;CYTK10,1;-1,gdp[in] -> dgdp[in] -> cmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | cdp[in] + dgdp[in] -> cmp[in] + dgtp[in],CDIPTr,-1,cmp[in] + h[in] + pail_hs[in] -> cdpdag_hs[in] + inost[in]'
    '203,11,gdp[in],dcmp[in],2,RNDR2;CYTK11,1;-1,gdp[in] -> dgdp[in] -> dcmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in],DCMPDA,1,dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in]'
    '204,11,gdp[in],dcmp[in],2,RNDR2;CYTK11,1;-1,gdp[in] -> dgdp[in] -> dcmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in],NTD3,1,dcmp[in] + h2o[in] -> dcyt[in] + pi[in]'
    '205,11,gdp[in],dgmp[in],2,RNDR2;DGK2m,1;-1,gdp[in] -> dgdp[in] -> dgmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in],NTD8,1,dgmp[in] + h2o[in] -> dgsn[in] + pi[in]'
    '206,11,gdp[in],ump[in],2,RNDR2;UMPK7,1;-1,gdp[in] -> dgdp[in] -> ump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in],NTD2,1,h2o[in] + ump[in] -> pi[in] + uri[in]'
    '207,11,gdp[in],ump[in],2,RNDR2;UMPK7,1;-1,gdp[in] -> dgdp[in] -> ump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in],r1156,-1,dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in]'
    '208,11,gdp[in],dump[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],TMDS,1,dump[in] + mlthf[in] -> dhf[in] + dtmp[in]'
    '209,11,gdp[in],dump[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],URIDK3,1,atp[in] + dump[in] -> adp[in] + dudp[in]'
    '210,11,gdp[in],dump[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],NTD1,1,dump[in] + h2o[in] -> duri[in] + pi[in]'
    '211,11,gdp[in],nh4[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],GLUDym,-1,akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in]'
    '212,11,gdp[in],nh4[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],r0527,-1,nh4[in] + nicrnt[in] -> h2o[in] + nmn[in]'
    '213,11,gdp[in],nh4[in],3,RNDR2;CYTK11;DCMPDA,1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in],r1384,-1,nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in]'
    '214,11,gdp[in],dgsn[in],3,RNDR2;DGK2m;NTD8,1;-1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in],PUNP4,1,dgsn[in] + pi[in] -> 2dr1p[in] + gua[in]'
    '215,11,gdp[in],uri[in],3,RNDR2;UMPK7;NTD2,1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in],PYNP2r,1,pi[in] + uri[in] -> r1p[in] + ura[in]'
    '216,11,gdp[in],dutp[in],3,RNDR2;UMPK7;r1156,1;-1;-1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in],DUTPDPm,1,dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in]'
    '217,11,gdp[in],uri[in],3,RNDR2;UMPK7;r1156,1;-1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in],PYNP2r,1,pi[in] + uri[in] -> r1p[in] + ura[in]'
    '218,11,gdp[in],dhf[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],r0226,1,dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in]'
    '219,11,gdp[in],dtmp[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],DTMPK,1,atp[in] + dtmp[in] -> adp[in] + dtdp[in]'
    '220,11,gdp[in],dtmp[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],NTD5,1,dtmp[in] + h2o[in] -> pi[in] + thymd[in]'
    '221,11,gdp[in],dtmp[in],4,RNDR2;CYTK11;DCMPDA;TMDS,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],RE0452M,1,datp[in] + dtmp[in] -> dadp[in] + dtdp[in]'
    '222,11,gdp[in],dudp[in],4,RNDR2;CYTK11;DCMPDA;URIDK3,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in],NDPK6,1,atp[in] + dudp[in] -> adp[in] + dutp[in]'
    '223,11,gdp[in],dudp[in],4,RNDR2;CYTK11;DCMPDA;URIDK3,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in],NDPK6m,1,atp[in] + dudp[in] -> adp[in] + dutp[in]'
    '224,11,gdp[in],dudp[in],4,RNDR2;CYTK11;DCMPDA;URIDK3,1;-1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in],r1156,-1,dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in]'
    '225,11,gdp[in],glu_L[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> glu_L[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],GGT6,1,glu_L[in] + leuktrE4[in] -> h2o[in] + leuktrF4[in]'
    '226,11,gdp[in],glu_L[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> glu_L[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],GLU5Km,1,atp[in] + glu_L[in] -> adp[in] + glu5p[in]'
    '227,11,gdp[in],glu_L[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> glu_L[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],r0641,-1,glu_L[in] + leuktrD4[in] -> h2o[in] + leuktrC4[in]'
    '228,11,gdp[in],nadp[in],4,RNDR2;CYTK11;DCMPDA;GLUDym,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '229,11,gdp[in],gsn[in],4,RNDR2;CYTK11;DCMPDA;r1384,1;-1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> gsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in],PUNP3,1,gsn[in] + pi[in] -> gua[in] + r1p[in]'
    '230,11,gdp[in],2dr1p[in],4,RNDR2;DGK2m;NTD8;PUNP4,1;-1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in],r0570,1,2dr1p[in] -> 2dr5p[in]'
    '231,11,gdp[in],2dr1p[in],4,RNDR2;DGK2m;NTD8;PUNP4,1;-1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in],2DR1PP,1,2dr1p[in] + h2o[in] -> drib[in] + pi[in]'
    '232,11,gdp[in],2dr1p[in],4,RNDR2;DGK2m;NTD8;PUNP4,1;-1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in],TMDPP,-1,2dr1p[in] + thym[in] -> pi[in] + thymd[in]'
    '233,11,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],NP1,1,h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in]'
    '234,11,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PPM,1,r1p[in] -> r5p[in]'
    '235,11,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '236,11,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP1,-1,ade[in] + r1p[in] -> adn[in] + pi[in]'
    '237,11,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP7,-1,r1p[in] + xan[in] -> pi[in] + xtsn[in]'
    '238,11,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP3,-1,gua[in] + r1p[in] -> gsn[in] + pi[in]'
    '239,11,gdp[in],r1p[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP5,-1,hxan[in] + r1p[in] -> ins[in] + pi[in]'
    '240,11,gdp[in],ura[in],4,RNDR2;UMPK7;NTD2;PYNP2r,1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],DURAD,-1,h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in]'
    '241,11,gdp[in],dump[in],4,RNDR2;UMPK7;r1156;DUTPDPm,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in],TMDS,1,dump[in] + mlthf[in] -> dhf[in] + dtmp[in]'
    '242,11,gdp[in],dump[in],4,RNDR2;UMPK7;r1156;DUTPDPm,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in],NTD1,1,dump[in] + h2o[in] -> duri[in] + pi[in]'
    '243,11,gdp[in],dump[in],4,RNDR2;UMPK7;r1156;DUTPDPm,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in],DCMPDA,-1,dump[in] + nh4[in] -> dcmp[in] + h2o[in] + h[in]'
    '244,11,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],NP1,1,h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in]'
    '245,11,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PPM,1,r1p[in] -> r5p[in]'
    '246,11,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '247,11,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP1,-1,ade[in] + r1p[in] -> adn[in] + pi[in]'
    '248,11,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP7,-1,r1p[in] + xan[in] -> pi[in] + xtsn[in]'
    '249,11,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP3,-1,gua[in] + r1p[in] -> gsn[in] + pi[in]'
    '250,11,gdp[in],r1p[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],PUNP5,-1,hxan[in] + r1p[in] -> ins[in] + pi[in]'
    '251,11,gdp[in],ura[in],4,RNDR2;UMPK7;r1156;PYNP2r,1;-1;-1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in],DURAD,-1,h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in]'
    '252,11,gdp[in],nadp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '253,11,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],FTHFL,1,atp[in] + for[in] + thf[in] -> 10fthf[in] + adp[in] + pi[in]'
    '254,11,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],FTHFLm,1,atp[in] + for[in] + thf[in] -> 10fthf[in] + adp[in] + pi[in]'
    '255,11,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],AICART,-1,fprica[in] + thf[in] -> 10fthf[in] + aicar[in]'
    '256,11,gdp[in],thf[in],5,RNDR2;CYTK11;DCMPDA;TMDS;r0226,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in],GARFT,-1,fgam[in] + h[in] + thf[in] -> 10fthf[in] + gar[in]'
    '257,11,gdp[in],dtdp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;DTMPK,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | atp[in] + dtmp[in] -> adp[in] + dtdp[in],NDPK4,1,atp[in] + dtdp[in] -> adp[in] + dttp[in]'
    '258,11,gdp[in],dtdp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;DTMPK,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | atp[in] + dtmp[in] -> adp[in] + dtdp[in],RE0453C,1,datp[in] + dtdp[in] -> dadp[in] + dttp[in]'
    '259,11,gdp[in],thymd[in],5,RNDR2;CYTK11;DCMPDA;TMDS;NTD5,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> thymd[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dtmp[in] + h2o[in] -> pi[in] + thymd[in],TMDPP,1,pi[in] + thymd[in] -> 2dr1p[in] + thym[in]'
    '260,11,gdp[in],dadp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;RE0452M,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | datp[in] + dtmp[in] -> dadp[in] + dtdp[in],r0345,-1,adp[in] + dadp[in] -> atp[in] + damp[in]'
    '261,11,gdp[in],dtdp[in],5,RNDR2;CYTK11;DCMPDA;TMDS;RE0452M,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | datp[in] + dtmp[in] -> dadp[in] + dtdp[in],NDPK4,1,atp[in] + dtdp[in] -> adp[in] + dttp[in]'
    '262,11,gdp[in],uri[in],5,RNDR2;CYTK11;DCMPDA;URIDK3;r1156,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dudp[in] -> uri[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | atp[in] + dump[in] -> adp[in] + dudp[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in],PYNP2r,1,pi[in] + uri[in] -> r1p[in] + ura[in]'
    '263,11,gdp[in],ncam[in],5,RNDR2;CYTK11;DCMPDA;GLUDym;NADPN,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],NMNS,1,h[in] + ncam[in] + prpp[in] -> nmn[in] + ppi[in]'
    '264,11,gdp[in],ncam[in],5,RNDR2;CYTK11;DCMPDA;GLUDym;NADPN,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | akg[in] + h[in] + nadph[in] + nh4[in] -> glu_L[in] + h2o[in] + nadp[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '265,11,gdp[in],r1p[in],5,RNDR2;CYTK11;DCMPDA;r1384;PUNP3,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> gsn[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in] | gsn[in] + pi[in] -> gua[in] + r1p[in],PPM,1,r1p[in] -> r5p[in]'
    '266,11,gdp[in],r1p[in],5,RNDR2;CYTK11;DCMPDA;r1384;PUNP3,1;-1;1;-1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> nh4[in] -> gsn[in] -> r1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in] | gsn[in] + pi[in] -> gua[in] + r1p[in],PYNP2r,-1,r1p[in] + ura[in] -> pi[in] + uri[in]'
    '267,11,gdp[in],2dr5p[in],5,RNDR2;DGK2m;NTD8;PUNP4;r0570,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in] -> 2dr5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in] | 2dr1p[in] -> 2dr5p[in],DRPA,1,2dr5p[in] -> acald[in] + g3p[in]'
    '268,11,gdp[in],drib[in],5,RNDR2;DGK2m;NTD8;PUNP4;2DR1PP,1;-1;1;1;1,gdp[in] -> dgdp[in] -> dgmp[in] -> dgsn[in] -> 2dr1p[in] -> drib[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dadp[in] + dgdp[in] -> datp[in] + dgmp[in] | dgmp[in] + h2o[in] -> dgsn[in] + pi[in] | dgsn[in] + pi[in] -> 2dr1p[in] + gua[in] | 2dr1p[in] + h2o[in] -> drib[in] + pi[in],DRBK,1,atp[in] + drib[in] -> 2dr5p[in] + adp[in] + h[in]'
    '269,11,gdp[in],nicrns[in],5,RNDR2;UMPK7;NTD2;PYNP2r;NP1,1;-1;1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> nicrns[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in],NICRNS,1,atp[in] + nicrns[in] -> adp[in] + h[in] + nicrnt[in]'
    '270,11,gdp[in],r5p[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PPM,1;-1;1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],RPI,1,r5p[in] -> ru5p_D[in]'
    '271,11,gdp[in],r5p[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PPM,1;-1;1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],TKT1,1,r5p[in] + xu5p_D[in] -> g3p[in] + s7p[in]'
    '272,11,gdp[in],rnam[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PNP,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> rnam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in],RNMK,1,atp[in] + rnam[in] -> adp[in] + h[in] + nmn[in]'
    '273,11,gdp[in],adn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP1,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],ADA,1,adn[in] + h2o[in] + h[in] -> ins[in] + nh4[in]'
    '274,11,gdp[in],adn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP1,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],AHC,-1,adn[in] + hcys_L[in] -> ahcys[in] + h2o[in]'
    '275,11,gdp[in],xtsn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP7,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> xtsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] + xan[in] -> pi[in] + xtsn[in],r1384,-1,nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in]'
    '276,11,gdp[in],gsn[in],5,RNDR2;UMPK7;NTD2;PYNP2r;PUNP3,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> gsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | gua[in] + r1p[in] -> gsn[in] + pi[in],r1384,1,gsn[in] + h2o[in] + h[in] -> nh4[in] + xtsn[in]'
    '277,11,gdp[in],56dura[in],5,RNDR2;UMPK7;NTD2;PYNP2r;DURAD,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> 56dura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],DHPM1,1,56dura[in] + h2o[in] -> cala[in] + h[in]'
    '278,11,gdp[in],nadp[in],5,RNDR2;UMPK7;NTD2;PYNP2r;DURAD,1;-1;1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | h2o[in] + ump[in] -> pi[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '279,11,gdp[in],dhf[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dhf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],r0226,1,dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in]'
    '280,11,gdp[in],dtmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],DTMPK,1,atp[in] + dtmp[in] -> adp[in] + dtdp[in]'
    '281,11,gdp[in],dtmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],NTD5,1,dtmp[in] + h2o[in] -> pi[in] + thymd[in]'
    '282,11,gdp[in],dtmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;TMDS,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dtmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in],RE0452M,1,datp[in] + dtmp[in] -> dadp[in] + dtdp[in]'
    '283,11,gdp[in],dcmp[in],5,RNDR2;UMPK7;r1156;DUTPDPm;DCMPDA,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> dutp[in] -> dump[in] -> dcmp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | dutp[in] + h2o[in] -> dump[in] + h[in] + ppi[in] | dump[in] + nh4[in] -> dcmp[in] + h2o[in] + h[in],NTD3,1,dcmp[in] + h2o[in] -> dcyt[in] + pi[in]'
    '284,11,gdp[in],nicrns[in],5,RNDR2;UMPK7;r1156;PYNP2r;NP1,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> nicrns[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nac[in] + r1p[in] -> nicrns[in] + pi[in],NICRNS,1,atp[in] + nicrns[in] -> adp[in] + h[in] + nicrnt[in]'
    '285,11,gdp[in],r5p[in],5,RNDR2;UMPK7;r1156;PYNP2r;PPM,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],RPI,1,r5p[in] -> ru5p_D[in]'
    '286,11,gdp[in],r5p[in],5,RNDR2;UMPK7;r1156;PYNP2r;PPM,1;-1;-1;1;1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> r5p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] -> r5p[in],TKT1,1,r5p[in] + xu5p_D[in] -> g3p[in] + s7p[in]'
    '287,11,gdp[in],rnam[in],5,RNDR2;UMPK7;r1156;PYNP2r;PNP,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> rnam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in],RNMK,1,atp[in] + rnam[in] -> adp[in] + h[in] + nmn[in]'
    '288,11,gdp[in],adn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP1,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],ADA,1,adn[in] + h2o[in] + h[in] -> ins[in] + nh4[in]'
    '289,11,gdp[in],adn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP1,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> adn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | ade[in] + r1p[in] -> adn[in] + pi[in],AHC,-1,adn[in] + hcys_L[in] -> ahcys[in] + h2o[in]'
    '290,11,gdp[in],xtsn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP7,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> xtsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | r1p[in] + xan[in] -> pi[in] + xtsn[in],r1384,-1,nh4[in] + xtsn[in] -> gsn[in] + h2o[in] + h[in]'
    '291,11,gdp[in],gsn[in],5,RNDR2;UMPK7;r1156;PYNP2r;PUNP3,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> r1p[in] -> gsn[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | gua[in] + r1p[in] -> gsn[in] + pi[in],r1384,1,gsn[in] + h2o[in] + h[in] -> nh4[in] + xtsn[in]'
    '292,11,gdp[in],56dura[in],5,RNDR2;UMPK7;r1156;PYNP2r;DURAD,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> 56dura[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],DHPM1,1,56dura[in] + h2o[in] -> cala[in] + h[in]'
    '293,11,gdp[in],nadp[in],5,RNDR2;UMPK7;r1156;PYNP2r;DURAD,1;-1;-1;1;-1,gdp[in] -> dgdp[in] -> ump[in] -> uri[in] -> ura[in] -> nadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dgdp[in] + udp[in] -> dgtp[in] + ump[in] | dudp[in] + h[in] + ump[in] -> dutp[in] + uri[in] | pi[in] + uri[in] -> r1p[in] + ura[in] | h[in] + nadph[in] + ura[in] -> 56dura[in] + nadp[in],NADPN,1,h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in]'
    '294,11,gdp[in],ncam[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;NADPN,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],NMNS,1,h[in] + ncam[in] + prpp[in] -> nmn[in] + ppi[in]'
    '295,11,gdp[in],ncam[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;NADPN,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> nadp[in] -> ncam[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | h2o[in] + nadp[in] -> adprbp[in] + h[in] + ncam[in],PNP,-1,h[in] + ncam[in] + r1p[in] -> pi[in] + rnam[in]'
    '296,11,gdp[in],10fthf[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;AICART,1;-1;1;1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in] -> 10fthf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | fprica[in] + thf[in] -> 10fthf[in] + aicar[in],MTHFC,-1,10fthf[in] + h[in] -> h2o[in] + methf[in]'
    '297,11,gdp[in],10fthf[in],6,RNDR2;CYTK11;DCMPDA;TMDS;r0226;GARFT,1;-1;1;1;1;-1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dhf[in] -> thf[in] -> 10fthf[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dhf[in] + h[in] + nadph[in] -> nadp[in] + thf[in] | fgam[in] + h[in] + thf[in] -> 10fthf[in] + gar[in],MTHFC,-1,10fthf[in] + h[in] -> h2o[in] + methf[in]'
    '298,11,gdp[in],dadp[in],6,RNDR2;CYTK11;DCMPDA;TMDS;DTMPK;RE0453C,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> dtdp[in] -> dadp[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | atp[in] + dtmp[in] -> adp[in] + dtdp[in] | datp[in] + dtdp[in] -> dadp[in] + dttp[in],r0345,-1,adp[in] + dadp[in] -> atp[in] + damp[in]'
    '299,11,gdp[in],2dr1p[in],6,RNDR2;CYTK11;DCMPDA;TMDS;NTD5;TMDPP,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> thymd[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dtmp[in] + h2o[in] -> pi[in] + thymd[in] | pi[in] + thymd[in] -> 2dr1p[in] + thym[in],r0570,1,2dr1p[in] -> 2dr5p[in]'
    '300,11,gdp[in],2dr1p[in],6,RNDR2;CYTK11;DCMPDA;TMDS;NTD5;TMDPP,1;-1;1;1;1;1,gdp[in] -> dgdp[in] -> dcmp[in] -> dump[in] -> dtmp[in] -> thymd[in] -> 2dr1p[in],gdp[in] + trdrd[in] -> dgdp[in] + h2o[in] + trdox[in] | dcdp[in] + dgdp[in] -> dcmp[in] + dgtp[in] | dcmp[in] + h2o[in] + h[in] -> dump[in] + nh4[in] | dump[in] + mlthf[in] -> dhf[in] + dtmp[in] | dtmp[in] + h2o[in] -> pi[in] + thymd[in] | pi[in] + thymd[in] -> 2dr1p[in] + thym[in],2DR1PP,1,2dr1p[in] + h2o[in] -> drib[in] + pi[in]'
});
writeSnapshotCSV(folder, '06_Neuron_Search_Coverage.csv', {
    'CounterID,InputC_ID,PathStates,NeuronCandidates,StateLimitReached,CandidateLimitReached'
    '1,gdp[in],1,0,0,0'
    '2,gdp[in],94,100,0,1'
    '3,itaccoa[in],1,0,0,0'
    '4,itaccoa[in],1,0,0,0'
    '5,mescoa[in],1,0,0,0'
    '6,gdp[in],1,0,0,0'
    '7,gdp[in],94,100,0,1'
    '8,mescoa[in],1,0,0,0'
    '9,hmgcoa[in],1,0,0,0'
    '10,gdp[in],1,0,0,0'
    '11,gdp[in],94,100,0,1'
    '12,succoa[in],1,0,0,0'
    '13,succoa[in],1,0,0,0'
    '14,sphings[in],1,0,0,0'
    '15,nrvnccoa[in],1,0,0,0'
    '16,CE5151[in],1,0,0,0'
    '17,CE5155[in],1,0,0,0'
    '18,odecoa[in],1,0,0,0'
    '19,mmcoa_S[in],1,0,0,0'
});
end

function writeSnapshotCSV(folder,name,lines)
path=fullfile(folder,name);
[fid,message]=fopen(path,'wt','n','UTF-8');
assert(fid>=0,'Anderson:Checkpoint','Could not open %s: %s',path,message);
closeFile=onCleanup(@()fclose(fid)); %#ok<NASGU>
count=fprintf(fid,'%s\n',strjoin(lines,newline));
assert(count>0&&isempty(ferror(fid)),'Anderson:Checkpoint','Could not write %s.',path);
end
