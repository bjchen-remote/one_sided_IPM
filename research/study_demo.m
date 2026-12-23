function [op,s,ctx,report]=study_demo(preset)
%STUDY_DEMO Exercise the interfaces with the published Gaussian initial field.
% No prior trajectory or user checkpoint is needed. This field is unsteady.
if nargin<1,preset='coarse';end
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'),fullfile(root,'tools'),'-begin');
assert(strcmp(which('ipm_cr.context'),fullfile(root,'src','+ipm_cr','context.m')), ...
    'ipm_study:Path','Start a new MATLAB session in one checkout.');
binary=fullfile(root,'src','+ipm_cr','+mesh',['sampleMex.' mexext]);
if ~isfile(binary),build_ipm_cr_native();rehash;end
assert(strcmp(which('ipm_cr.mesh.sampleMex'),binary),'ipm_study:Path','Wrong native kernel.');
opts=struct('geometry',struct('preset',preset),'background',struct('kind','none'));
[s,ctx]=ipm_cr.init(opts);
op=ipm_study(s,ctx,[],0);
g=ctx.mesh;X=op.pack(struct('core',g.core.X,'polar',g.polar.X));
Y=op.pack(struct('core',g.core.Y,'polar',g.polar.Y));
v=op.project(X.*Y.*exp(-X.^2-Y.^2));
before=ctx.stats();[Jv,Av,e]=op.apply(v);
Bvv=op.pair(e,e);after=ctx.stats();
[~,hist]=ipm_rescale(op.apply,v,1e-4,2);
report=struct('nodes',op.n,'poissonForBoth',after.rhsPoissonCalls-before.rhsPoissonCalls, ...
    'tangentDefect',norm(op.wall(Jv),inf),'materialNorm',norm(Av), ...
    'quadraticNorm',norm(Bvv),'rescaledHistory',hist,'baseResidual',norm(op.F,inf));
disp(report)
end
