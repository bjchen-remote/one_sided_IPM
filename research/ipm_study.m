function op=ipm_study(s,ctx,W,x0)
%IPM_STUDY Frozen-sign operators for a centered full density on a fixed mesh.
%   op=ipm_study(s,ctx,[],x0) uses s.W. W may be an active column vector.
%   [Jv,Av,e]=op.apply(v) uses one velocity solve. Jv is the projected
%   steady-state action on an IPC-tangent input. Av uses a wall anchor.
%   A nonsteady base gives a frozen-coefficient experiment only.
if nargin<3,W=[];end
if nargin<4,x0=0;end
g=ctx.mesh;a=ctx.spline; nc=nnz(g.core.active);n=nc+nnz(g.polar.active);
assert(strcmp(s.ctxId,ctx.id),'ipm_study:Context','State and context must come from the same mesh.');
if isempty(W),W=pack(s.W);elseif isstruct(W),W=pack(W);end
origin=find(g.core.active & g.core.Y==0 & g.core.X==0);
assert(isscalar(origin));org=nnz(g.core.active(1:origin));
assert(g.core.active(origin),'ipm_study:Origin','The origin must be active.');
assert(isa(W,'double') && isreal(W) && isequal(size(W),[n,1]) && W(org)==0, ...
    'ipm_study:Field','Supply a real centered full density in active node order.');
% The research equation evolves full W, even when the production state also stores eta.
st=struct('ctxId',ctx.id,'scale',s.scale,'rhs',struct('c_l',s.rhs.c_l,'c_r',s.rhs.c_r),'W',unpack(W));
[ref,fullW]=ipm_cr.rhs(st,ctx);
rw=ipm_cr.mesh.interpolate.sample(fullW,ctx.wallMap);rw(1,:)=0;
[measure,observe]=ipm_cr.gauge.observe.wall(rw,ctx.wallR,ctx.wall,struct('interpolation','linear'));
assert(~measure.peak.tieNonunique && measure.peak.curvature<0,'ipm_study:Peak','Select a differentiable wall peak.');
ell=double(ref.c_l);alpha=double(ref.c_omega);delta=double(ref.delta);
co=cos(g.polar.theta(:)');si=sin(g.polar.theta(:)');si([1,end])=0;radius=g.polar.r(:);
one=ones(size(g.polar.X));zero=zeros(size(one));
[B,D]=ipm_cr.space.basis.evaluate(a.x,x0);
row=full(B/a.x.E);grow=full(D/a.x.E);
[~,k]=min(abs(x0-g.core.x));
% Base speed in the original IPC chart. Transport uses log(r), theta outside.
d1=join(g.core.X,one);d2=join(g.core.Y,zero);
k1=join(ones(size(g.core.X)),co./radius);k2=join(zeros(size(g.core.Y)),-si./radius);
[b1,b2]=relative(ref.physical,double(ref.Uref));
b1=b1+ell*d1+delta*k1;b2=b2+ell*d2+delta*k2;
sg1=sign(b1);sg2=sign(b2);
[dx,dy]=weak(fullW);
G=[center(-d1.*dx-d2.*dy),W,center(-k1.*dx-k2.*dy)];
H=[wall(G(:,1)),wall(G(:,2)),wall(G(:,3))];
op=struct('n',n,'contextId',ctx.id,'origin',org,'W',W,'q',pack(ref.q),'F',pack(ref.F),'G',G,'H',H, ...
    'l',ell,'a',alpha,'anchor',x0,'precision','double','pack',@pack,'unpack',@unpack, ...
    'wall',@wall,'project',@project,'apply',@apply,'material',@material,'linear',@linear,'pair',@pair, ...
    'element',@element,'speed1',b1,'speed2',b2,'baseDx',dx,'baseDy',dy);
    function u=join(core,polar)
        u=[core(g.core.active);polar(g.polar.active)];
    end
    function v=pack(f)
        v=join(f.core,f.polar);
    end
    function f=unpack(v)
        assert(isequal(size(v),[n,1]) && isreal(v),'ipm_study:Size','Expected a real active column.');
        f=struct('core',zeros(size(g.core.X)),'polar',zeros(size(g.polar.X)));
        f.core(g.core.active)=v(1:nc);f.polar(g.polar.active)=v(nc+1:end);
    end
    function z=center(z)
        z=z-z(org);
    end
    function u=wall(v)
        rw1=ipm_cr.mesh.interpolate.sample(unpack(v),ctx.wallMap);rw1(1,:)=0;
        out=observe(rw1);u=out.rate.normalized;
    end
    function [v,c]=project(v)
        v=center(v);c=-(H\wall(v));v=v+G*c;
    end
    function [vx,vy]=relative(u,offset)
        xx=double(u.core.u1-offset);yy=double(u.core.u2);yy(1,:)=0;
        px=double(u.polar.u1-offset);py=double(u.polar.u2);py(:,[1,end])=0;
        ang=(-px.*si+py.*co)./radius;ang(:,[1,end])=0;
        vx=join(xx,(px.*co+py.*si)./radius);vy=join(yy,ang);
    end
    function [p1,p2]=weak(f)
        [xc,xq]=ipm_cr.space.basis.differentiate(a.x,f.core.',true);
        [yc,yq]=ipm_cr.space.basis.differentiate(a.y,f.core,true);
        [rc,rq]=ipm_cr.space.basis.differentiate(a.t,f.polar,true);
        [ac,aq]=ipm_cr.space.basis.differentiate(a.theta,f.polar.',true);
        p1=join(xc.',rc)+sg1.*join(xq.',rq);
        p2=join(yc,ac.')+sg2.*join(yq,aq.');
    end
    function e=element(v)
        f=ipm_cr.mesh.exchange(unpack(v),g);
        grad=ipm_cr.space.basis.gradient(f,g,a);
        source=ipm_cr.mesh.exchange(struct('core',grad.core.x,'polar',grad.polar.x),g);
        u=ctx.velocity(source,false);
        uk=u.core.u1(1,k);offset=uk+row*double(u.core.u1(1,:)-uk).';
        [vx,vy]=relative(u,offset);
        [vx1,vy1]=weak(f);
        e=struct('u',v,'q',pack(source),'v1',vx,'v2',vy,'dx',vx1,'dy',vy1, ...
            'trace',[grow*(f.core(1,:)-f.core(1,k)).';-row*grad.core.y(1,:).'; ...
                     grow*double(u.core.u1(1,:)-offset).']);
    end
    function z=pair(e,f)
        z=center(-e.v1.*f.dx-e.v2.*f.dy);
    end
    function v=linear(e)
        v=center(-b1.*e.dx-b2.*e.dy-e.v1.*dx-e.v2.*dy+alpha*e.u);
    end
    function [v,e]=material(u)
        e=element(u);v=linear(e);
    end
    function [v,w,e]=apply(u)
        [w,e]=material(u);v=project(w);
    end
end
