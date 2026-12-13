function precondition=ipm_transport_factor(ctx,op,damping)
%IPM_TRANSPORT_FACTOR Approximate inverse for Krylov iterations on this mesh.
% Piecewise-linear upwind surrogate used only inside the preconditioner.
% All residuals and Jacobian actions use the full quintic solver.
if nargin<3,damping=.06;end
validateattributes(damping,{'double'},{'scalar','positive','finite'})
g=ctx.mesh;ax=ctx.spline;nc=nnz(g.core.active);n=op.n;E=g.exchange;
assert(strcmp(ctx.id,op.contextId),'ipm_study:Context','Rebuild on the same grid as the linearization.');
C=patch(ax.y.nodes,ax.x.nodes,g.core.activeIndices,op.speed2(1:nc),op.speed1(1:nc));
P=patch(ax.t.nodes,ax.theta.nodes,g.polar.activeIndices,op.speed1(nc+1:end),op.speed2(nc+1:end));
A=[C(:,E.coreDonorIndices),C(:,E.coreGhostIndices)*E.coreFromPolar; ...
   P(:,E.polarGhostIndices)*E.polarFromCore,P(:,E.polarDonorIndices)]+damping*speye(n);
A(op.origin,:)=0;A(op.origin,op.origin)=1;
d=1./full(max(abs(A),[],2));
[L,U,perm]=ilu(spdiags(d,0,n,n)*A,struct('type','ilutp','droptol',.0015,'thresh',.5,'udiag',1));
precondition=@(x)-(U\(L\(perm*(d.*x))));
end

function A=patch(y,x,id,by,bx)
n=numel(id);ny=numel(y);nx=numel(x);
[lo,hi]=differences(y);
A=advect(by,kron(speye(nx),lo),kron(speye(nx),hi));
[lo,hi]=differences(x);
A=A+advect(bx,kron(lo,speye(ny)),kron(hi,speye(ny)));
    function B=advect(b,left,right)
        B=spdiags(max(b,0),0,n,n)*left(id,:)+spdiags(min(b,0),0,n,n)*right(id,:);
    end
end

function [lo,hi]=differences(x)
j=(1:numel(x)-1)';invh=1./diff(x(:));
D=sparse([j;j],[j;j+1],[-invh;invh],numel(j),numel(x));
lo=[D(1,:);D];hi=[D;D(end,:)];
end
