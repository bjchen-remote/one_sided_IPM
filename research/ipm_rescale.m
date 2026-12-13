function [v,history]=ipm_rescale(action,v,dt,count,weight)
%IPM_RESCALE Fixed-step normalized RK4 for any real linear action.
% history columns: elapsed time, accumulated log norm, measured decay rate.
% The input and the returned vector have no prescribed orientation.
if nargin<5,weight=ones(size(v));end
validateattributes(v,{'double'},{'column','finite','real','nonempty'})
assert(any(v),'ipm_study:ZeroSeed','Normalization requires a nonzero seed.');
validateattributes(dt,{'double'},{'scalar','positive','finite'})
validateattributes(count,{'numeric'},{'scalar','integer','nonnegative'})
validateattributes(weight,{'double'},{'size',size(v),'positive','finite'})
v=v/norm(weight.*v);
history=zeros(count,3);logAmp=0;
for j=1:count
    a=action(v);
    b=action(v+dt/2*a);
    c=action(v+dt/2*b);
    d=action(v+dt*c);
    v=v+dt/6*(a+2*b+2*c+d);
    scale=norm(weight.*v);
    v=v/scale;
    logAmp=logAmp+log(scale);
    history(j,:)=[j*dt,logAmp,-log(scale)/dt];
end
end
