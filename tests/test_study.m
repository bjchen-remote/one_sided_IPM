function r=test_study()
%TEST_STUDY Portable entry, tangent action, one-solve reuse and mode recovery.
root=fileparts(fileparts(mfilename('fullpath')));
% Budget includes the production path, native build and supervisor.
src=fullfile(root,'src','+ipm_cr');
count=numel(dir(fullfile(src,'**','*.m')))+numel(dir(fullfile(src,'**','*.cpp')))+4;
assert(count<=30,'ipm_study:Budget','Production solver exceeds the 30-file budget.');
addpath(fullfile(root,'research'),'-begin')
[op,s,ctx,d]=study_demo();
assert(d.poissonForBoth==1 && d.tangentDefect<1e-10)
assert(isequal(op.pack(op.unpack(op.W)),op.W))
assert(norm(op.F-op.pack(s.rhs.F),inf)<1e-8)
g=ctx.mesh;
x=op.pack(struct('core',g.core.X,'polar',g.polar.X));
y=op.pack(struct('core',g.core.Y,'polar',g.polar.Y));
v=op.project(x.*(1+y).*exp(-x.^2-y.^2));w=op.project(y.*cos(x).*exp(-x.^2-y.^2));
assert(norm(op.project(v)-v,inf)<1e-10 && norm(op.wall(v),inf)<1e-10)
[J,A,e]=op.apply(v);f=op.element(w);
assert(norm(op.project(A)-J,inf)<1e-10)
assert(norm(op.apply(v+w)-J-op.apply(w),inf)<1e-8)
assert(norm(op.pair(e,f)+op.pair(f,e)+op.pair(e,e)+op.pair(f,f)- ...
    sum_pair(op,v+w),inf)<1e-8)
% Centered finite difference of the frozen-sign quadratic.
% At fixed l,a,delta hold the base drift, perturb the flow about the wall anchor.
t=2^-12;fd=(poly(op,e,t)-poly(op,e,-t))/(2*t);
err=norm(fd-A,inf)/norm(A,inf);
assert(err<1e-8 && A(op.origin)==0)
pc=ipm_transport_factor(ctx,op);
pre=pc(v);assert(isequal(size(pre),size(v)) && all(isfinite(pre)))
% Explicit system with independently known eigenvalue and forced powers.
T=struct('n',4,'origin',1,'material',@(x)[0;-.2;-.7;-1.1].*x, ...
    'element',@(x)x,'pair',@(x,y)[0;0;x(2)*y(2);x(2)*y(3)+x(3)*y(2)]);
u=[0;1;.03;-.02];
b=ipm_modes(T,u,.18,order=3,corrections=4,tolerance=1e-12, ...
    weight=[1;1;3;4],precondition=@(x)x.*[1;3;2;1]);
assert(abs(b.mu-.2)<1e-10 && norm(b.absoluteResidual,inf)<1e-9)
assert(abs(b.V(3,2)-10/3)<1e-9 && abs(b.V(4,3)-40/3)<1e-8)
[vec,log]=ipm_rescale(T.material,[0;1;0;0],.01,10);
assert(abs(log(end,3)-.2)<1e-10 && abs(norm(vec)-1)<1e-12)
r=struct('solverFiles',count,'nodes',op.n,'calls',d.poissonForBoth,'tangent',d.tangentDefect, ...
    'difference',err,'eigenRate',b.mu,'residuals',b.absoluteResidual,'passed',true);
disp(jsonencode(r))
end
function v=sum_pair(op,u)
e=op.element(u);v=op.pair(e,e);
end
function z=poly(op,e,t)
z=-(op.speed1+t*e.v1).*(op.baseDx+t*e.dx)-(op.speed2+t*e.v2).*(op.baseDy+t*e.dy)+op.a*(op.W+t*e.u);
z=z-z(op.origin);
end
