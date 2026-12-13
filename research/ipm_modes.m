function out=ipm_modes(op,v,mu,opts)
%IPM_MODES Bordered Newton correction and forced powers of a real mode.
% op.material(v) = A v; op.element(v) prepares a bilinear argument.
% The coefficient of z^k solves (A+k*mu)*v_k = -sum B(v_j,v_(k-j)).
% Supply a centered, nonzero mode seed. Check the returned residuals.
arguments
    op (1,1) struct
    v (:,1) double {mustBeReal,mustBeFinite}
    mu (1,1) double {mustBeReal,mustBeFinite}
    opts.order (1,1) double {mustBePositive,mustBeInteger} = 2
    opts.corrections (1,1) double {mustBeNonnegative,mustBeInteger} = 1
    opts.restart (1,1) double {mustBePositive,mustBeInteger} = 20
    opts.cycles (1,1) double {mustBePositive,mustBeInteger} = 2
    opts.tolerance (1,1) double {mustBePositive} = 1e-8
    opts.weight (:,1) double {mustBePositive,mustBeFinite} = ones(size(v))
    opts.precondition (1,1) function_handle = @(x)x
end
n=numel(v);w=opts.weight;apply=op.material;
assert(numel(w)==n && n==op.n && norm(v)>0 && v(op.origin)==0, ...
    'ipm_study:ModeInput','Expected a nonzero centered seed and matching weights.');
wnorm=@(x)norm(w.*x);
v=v/wnorm(v);
hist=zeros(opts.corrections,4);
% Solve orthogonally to the current seed. Keep the operator matrix-free.
for i=1:opts.corrections
    v0=v;mu0=mu;unit=w.*v0;
    F=apply(v0)+mu0*v0;
    [delta,flag,rel]=solve(@bordered,[-w.*F;0],@preborder);
    v=v0+delta(1:n)./w;v(op.origin)=0;v=v/wnorm(v);mu=mu0+delta(end);
    hist(i,:)=[mu0,wnorm(F),flag,rel];
end
m=opts.order;V=zeros(n,m);V(:,1)=v;elem=cell(1,m);
res=zeros(1,m);rhsNorm=zeros(1,m);gm=zeros(m-1,2);
res(1)=wnorm(apply(v)+mu*v);rhsNorm(1)=wnorm(v);
for k=2:m
    elem{k-1}=op.element(V(:,k-1));
    rhs=zeros(n,1);
    for j=1:k-1
        rhs=rhs-op.pair(elem{j},elem{k-j});
    end
    A=@(x)w.*(apply(x./w)+k*mu*(x./w));
    [x,flag,rel]=solve(A,w.*rhs,@weighted);
    x(op.origin)=0;
    V(:,k)=x./w;
    res(k)=norm(A(x)-w.*rhs);rhsNorm(k)=wnorm(rhs);
    gm(k-1,:)=[flag,rel];
end
out=struct('V',V,'mu',mu,'absoluteResidual',res,'rhsNorm',rhsNorm, ...
    'newton',hist,'forcedGMRES',gm);
    function [sol,code,relative]=solve(fun,target,pre)
        % With no restart MATLAB counts individual iterations, not cycles.
        dim=numel(target);
        if opts.restart>=dim
            restart=[];limit=dim;
        else
            restart=opts.restart;limit=opts.cycles;
        end
        % Right preconditioning keeps the residual in the requested weighted norm.
        [y,code,relative]=gmres(@(x)fun(pre(x)),target,restart,opts.tolerance,limit);
        sol=pre(y);
    end
    function y=bordered(x)
        h=x(1:n);y=[w.*apply(h./w)+mu0*h+unit*x(end);unit'*h];
    end
    function y=weighted(x)
        y=w.*opts.precondition(x./w);y(op.origin)=x(op.origin);
    end
    function y=preborder(x)
        y=[weighted(x(1:n));x(end)];
    end
end
