function varargout=history(action,varargin)
%HISTORY Accepted-step columns, observations and durable run summaries.
switch action
    case 'columns',varargout{1}=columns();
    case 'row',varargout{1}=history_row(varargin{:});
    case 'summary',varargout{1}=finish_summary(varargin{:});
    case 'export',varargout{1}=export_fields(varargin{:});
    case 'write',write_summary(varargin{:});
    otherwise,error('ipm_cr:HistoryAction','Unknown history action %s.',action);
end
end

function names=columns()
names={'step','tau','physicalTime','physicalTimeLow','dt','maximumStageRate','maximumStageCfl', ...
    'configuredCfl','stepSeconds','accumulatedWallSeconds','gaugeResidualInfinity', ...
    'poissonBackwardError','poissonStrongResidual','poissonStrongAvailable','overlapValueMismatch', ...
    'overlapVelocityMismatch','normalFluxMismatch','traceResidual','cl','cw','cr', ...
    'wallI','wallP','wallC','centeredDensityMin','centeredDensityMax','densityOrigin', ...
    'totalDensityMin','totalDensityMax','QInfinity','centeredFInfinity', ...
    'rhsEvaluations', ...
    'peakTieStages','minimumPeakCurvatureMagnitude'};
end

function row=history_row(s,info,wall)
p=s.rhs.poisson;
peakTies=0;peakCurvature=NaN;
if isfield(info,'stagePeakDiagnostics')&&~isempty(info.stagePeakDiagnostics)
    peaks=info.stagePeakDiagnostics;peakTies=nnz([peaks.tieNonunique]);
    peakCurvature=min(abs([peaks.curvature]));
end
centeredMin=min([min(s.W.core,[],'all'),min(s.W.polar,[],'all')]);
centeredMax=max([max(s.W.core,[],'all'),max(s.W.polar,[],'all')]);
row=[s.step,s.scale.canonicalTime,s.scale.physicalTime,s.scale.physicalTimeLow, ...
    get(info,'dt',NaN),get(info,'maximumStageRate',NaN),get(info,'realizedMaximumStageCfl',NaN), ...
    get(info,'configuredCfl',NaN),get(info,'seconds',0),wall, ...
    max(max(abs(s.rhs.gaugeResidual)),get(info,'maximumStageGaugeResidual',0)),get(p,'linearSolveBackwardError',NaN), ...
    get(p,'strongResidual',NaN),get(p,'strongResidualAvailable',false), ...
    get(p,'overlapValueMismatch',NaN),get(p,'overlapVelocityMismatch',NaN), ...
    get(p,'normalFluxMismatch',NaN),get(p,'traceResidual',NaN), ...
    s.rhs.c_l,s.rhs.c_omega,s.rhs.c_r,s.rhs.measurement.I,s.rhs.measurement.P,s.rhs.measurement.C, ...
    centeredMin,centeredMax,s.scale.densityOrigin,centeredMin+s.scale.densityOrigin, ...
    centeredMax+s.scale.densityOrigin, ...
    max([max(abs(s.rhs.Q.core),[],'all'),max(abs(s.rhs.Q.polar),[],'all')]), ...
    max([max(abs(s.rhs.F.core),[],'all'),max(abs(s.rhs.F.polar),[],'all')]), ...
    get(info,'rhsEvaluations',0),peakTies,peakCurvature];
end

function s=finish_summary(s,status,state,g,method,history,names,pointer,priorWall,elapsed)
s.status=status;s.endedUtc=ipm_cr.io.identity('utc');s.tau=state.scale.canonicalTime;s.steps=state.step;
s.invocationWallSeconds=elapsed;s.accumulatedWallSeconds=priorWall+elapsed;
s.physicalTime=state.scale.physicalTime;s.physicalTimeLow=state.scale.physicalTimeLow;
s.physicalTimeTail=get(state.scale,'physicalTimeTail',zeros(1,2));
s.rates=[state.rhs.c_l,state.rhs.c_omega,state.rhs.c_r];s.explicitOptions=method;
s.timeIntegrator='rk4';s.spatialMethod='quintic_bspline';
s.coreSize=size(state.W.core);s.polarSize=size(state.W.polar);s.activeDofCount=g.activeDofCount;
s.acceptedCheckpoint=pointer;s.historyRows=size(history,1);s.historyColumns=names;
s.maximumStageCfl=finite_max(history(:,strcmp(names,'maximumStageCfl')));
s.maximumRecordedGaugeResidual=finite_max(history(:,strcmp(names,'gaugeResidualInfinity')));
s.maximumRecordedPoissonBackwardError=finite_max(history(:,strcmp(names,'poissonBackwardError')));
s.maximumRecordedStrongResidual=finite_max(history(:,strcmp(names,'poissonStrongResidual')));
s.strongResidualAvailableRows=nnz(history(:,strcmp(names,'poissonStrongAvailable')));
s.totalRhsEvaluations=sum(history(:,strcmp(names,'rhsEvaluations')));
s.nonuniquePeakStageCount=sum(history(:,strcmp(names,'peakTieStages')));
curvature=history(:,strcmp(names,'minimumPeakCurvatureMagnitude'));
curvature=curvature(isfinite(curvature));s.minimumRecordedPeakCurvatureMagnitude=min(curvature);
s.finalDensityRange=state.scale.densityOrigin+[min([state.W.core(:);state.W.polar(:)]), ...
    max([state.W.core(:);state.W.polar(:)])];
s.finalQInfinity=max([max(abs(state.rhs.Q.core),[],'all'),max(abs(state.rhs.Q.polar),[],'all')]);
s.targetReached=state.scale.canonicalTime>=s.targetTau;
s.finalPoissonDiagnostics=state.rhs.poisson;
end

function write_summary(folder,summary,history,historyColumns)
temporary=fullfile(folder,'summary.writing.mat');save(temporary,'summary','history','historyColumns','-v7.3');
[ok,message]=movefile(temporary,fullfile(folder,'summary.mat'),'f');assert(ok,'ipm_cr:ExplicitSummary','%s',message);
ipm_cr.io.identity('json',fullfile(folder,'summary.json'),summary);
end

function value=get(s,name,default)
if isfield(s,name),value=s.(name);else,value=default;end
end

function value=finite_max(values)
values=values(isfinite(values));if isempty(values),value=NaN;else,value=max(values);end
end

function info=export_fields(s,ctx,folder,meta,history,names)
%PACK Write an accepted native scientific-data package; never saves a context.
% W is centered canonical density, eta is its analytic residual; R=a+W.
% Native overlap copies remain distinct. No display interpolation is applied.
if nargin<4,meta=struct();end
if nargin<5,history=[];names={};end
assert(strcmp(s.ctxId,ctx.id)&&isequaln(s.ctxKey,ctx.key), ...
    'ipm_cr:PackState','Use an accepted state and its own context.');
assert(s.rhs.diagnosticsComplete,'ipm_cr:PackDiagnostics','Complete endpoint fields are required.');
assert(isequaln(ctx.identity.source,ipm_cr.io.identity('source'))&& ...
    isequaln(ctx.identity.authority,ipm_cr.io.identity('authority',ipm_cr.io.identity('root'),ctx.opts.initial)), ...
    'ipm_cr:PackIdentity','Source or initial datum changed after this state was initialized.');
if ~isfolder(folder),mkdir(folder);end
parent=fullfile(folder,'data');if ~isfolder(parent),mkdir(parent);end
temporary=tempname(parent);mkdir(temporary);
[~,nonce]=fileparts(temporary);target=fullfile(parent,sprintf('step%012d_%s',s.step,nonce));
data=struct('format','ipm_cr_science_v1','createdUtc',ipm_cr.io.identity('utc'), ...
    'step',s.step,'scale',s.scale,'method',ctx.opts,'reference',s.originalAuthority, ...
    'source',ctx.identity.source,'initial',ctx.identity.authority, ...
    'coordinateFrame','canonical upper half-plane; rows y/r, columns x/theta', ...
    'densityDefinition','R=densityOrigin+W; W=eta+analytic background when eta exists; rho_phys=R*exp(-logC_omega)', ...
    'overlapDefinition','Both active interiors retained; duplicate overlap is not a physical quadrature.', ...
    'scaleMap','x_phys=(X-X_shift)*exp(-logC_l); y_phys=Y*exp(-logC_l); rho_phys=exp(-logC_omega)*(densityOrigin+W); u_phys=exp(-logC_omega)*u', ...
    'rates',struct('c_l',s.rhs.c_l,'c_omega',s.rhs.c_omega,'c_r',s.rhs.c_r, ...
        'delta',s.rhs.delta,'Uref',s.rhs.Uref), ...
    'gauge',struct('measurement',s.rhs.measurement,'residual',s.rhs.gaugeResidual), ...
    'poisson',s.rhs.poisson,'meta',meta,'mesh',struct(),'fields',struct());
if isfield(s,'remesh'),data.remeshController=s.remesh;end
if isfield(s,'import'),data.seedImport=s.import;end
data.geometryKey=ctx.mesh.geometryKey;
for patch={'core','polar'}
    key=patch{1};g=ctx.mesh.(key);
    grid=struct('X',g.X,'Y',g.Y,'active',g.active,'ghost',g.ghost);
    if strcmp(key,'core'),grid.x=g.x;grid.y=g.y;
    else,grid.r=g.r;grid.theta=g.theta;end
    data.mesh.(key)=grid;
    v=struct('W',s.W.(key),'q',s.rhs.q.(key),'F',s.rhs.F.(key),'Q',s.rhs.Q.(key), ...
        'u1',s.rhs.physical.(key).u1,'u2',s.rhs.physical.(key).u2, ...
        'u1Centered',s.rhs.physical.(key).u1-s.rhs.Uref);
    if isfield(s,'eta'),v.eta=s.eta.(key);end
    if isfield(s.rhs.physical.(key),'psi'),v.psi=s.rhs.physical.(key).psi;end
    data.fields.(key)=v;
end
save(fullfile(temporary,'fields.mat'),'data','-v7.3');
metadata=rmfield(data,{'mesh','fields'});
metadata.gauge=struct('I',s.rhs.measurement.I,'P',s.rhs.measurement.P, ...
    'C',s.rhs.measurement.C,'peakX',s.rhs.measurement.peak.x, ...
    'residual',s.rhs.gaugeResidual,'fullFunctionalsInMat',true);
metadata.fieldFile='fields.mat';metadata.fieldSHA256=ipm_cr.io.identity('sha',fullfile(temporary,'fields.mat'));
metadata.meshSize=struct('core',size(s.W.core),'polar',size(s.W.polar));
metadata.steadyStateCertified=false;metadata.trajectoryAccuracyCertified=false;
if ~isempty(history)
    assert(size(history,2)==numel(names),'ipm_cr:PackHistory','History schema mismatch.');
    writetable(array2table(history,'VariableNames',names),fullfile(temporary,'history.csv'));
    metadata.historyFile='history.csv';metadata.historySHA256=ipm_cr.io.identity('sha',fullfile(temporary,'history.csv'));
end
ipm_cr.io.identity('json',fullfile(temporary,'metadata.json'),metadata);
[ok,message]=movefile(temporary,target);assert(ok,'ipm_cr:PackCommit','%s',message);
info=struct('format','ipm_cr_science_package_v1','folder',target, ...
    'fieldFile','fields.mat','fieldSHA256',metadata.fieldSHA256, ...
    'metadataFile','metadata.json','metadataSHA256',ipm_cr.io.identity('sha',fullfile(target,'metadata.json')), ...
    'nativeOnly',true,'steadyStateCertified',false);
end
