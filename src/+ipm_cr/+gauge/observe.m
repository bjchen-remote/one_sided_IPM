classdef observe
    %OBSERVE Original wall traces, I/P/C observables and their time derivatives.
    methods (Static)
        function [measurement,rateEvaluator]=wall(field,r,wallOps,options)
            %WALLMEASURE Original I/P/C with a constant-shifted natural-spline peak.
            % Subtracting max(q) changes neither the mathematical natural spline nor
            % its maximizing location/functional rows. It prevents a P-scaled tie band
            % from selecting a nearby node instead of the stationary maximum. In the
            % shifted data every node is nonpositive; the local overshoot and its tie
            % tolerance then have the same small scale near a knot crossing.
            % I, C, all original references, wall sampling, and rate sampling remain
            % those of ipm_cr.gauge.measure. Its bound rate closure uses the same single
            % centered peak computation. Independent endpoint audits call wall afresh.
            if nargin<4,options=struct();end
            assert(isstruct(options)&&isscalar(options),'polar:WallOptions', ...
                'Measurement options must be a scalar structure.');
            options.centerPeak=true;
            [measurement,rateEvaluator]=ipm_cr.gauge.observe.measure(field,r,wallOps,options);
        end

        function [measurement,rateEvaluator] = measure(field,r,wallOps,options)
            %POLAR_WALL_MEASUREMENT Evaluate the original Cartesian wall I/P/C gauges.
            % field is [numel(r),ntheta], with columns 1/end at theta=0/pi. Set
            % options.radialDimension=2 for [ntheta,numel(r)]. The two rays are joined
            % into an increasing signed X axis, with the origin represented once.
            % wallOps.x, wallOps.Dx and wallOps.rescaling are the ORIGINAL measurement
            % operators and persisted references; this routine never initializes them.
            % options.rateField, when present, is a full polar RHS of the same size.
            % Optional second output rateEvaluator(rhs,rateOptions) binds this exact
            % density and geometry. It reuses the fixed I/P/C functionals, sampling only
            % rhs and its paired rate offsets. No cross-state persistent cache is used.
            % With paired options.fieldOffset/wallOffset, sample field-fieldOffset and
            % add wallOffset on ORIGINAL x. Rate offsets are independently paired as
            % rateFieldOffset/wallRateOffset.
            % Offsets do not redefine observables or references. Their rate values must
            % be supplied consistently by the caller for every trial gauge/RHS.
            %
            % The default interpolation is LINEAR IN THE DATA. This is necessary for
            % exact c_omega elimination: M(B+c_omega*R)=M(B)+c_omega*M(R). 'spline'
            % is also data-linear; 'pchip' is an explicit diagnostic option and is not.
            % The nonlinear pchip variant is retained for explicit diagnostic use.
            % options.centerPeak=true computes the original global spline maximum from
            % q-max(q) once, then restores its amplitude; I/C and fixed references stay
            % unchanged. The original I/C observables use finite-axis piecewise-linear
            % and trapezoidal quadrature, not exact continuum wall integrals.


            if nargin<4,options=struct();end
            assert(isstruct(options) && isscalar(options), ...
                'polar:WallOptions','Measurement options must be a scalar structure.');
            method='linear';radialDimension=1;centerPeak=false;
            if isfield(options,'interpolation'),method=options.interpolation;end
            if isfield(options,'radialDimension'),radialDimension=options.radialDimension;end
            if isfield(options,'centerPeak'),centerPeak=options.centerPeak;end
            validateattributes(centerPeak,{'logical'},{'scalar'});
            assert(ischar(method) || (isstring(method) && isscalar(method)), ...
                'polar:WallInterpolation','Specify linear, spline or pchip interpolation.');
            method=char(method);
            assert(ismember(method,{'linear','spline','pchip'}), ...
                'polar:WallInterpolation','Only linear, spline and pchip are supported.');
            assert(isscalar(radialDimension) && ismember(radialDimension,[1,2]), ...
                'polar:WallOrientation','radialDimension must be 1 or 2.');
            validateattributes(r,{'numeric'},{'real','finite','vector','increasing'});
            r=r(:);
            assert(numel(r)>=3 && r(1)==0 && r(end)>0, ...
                'polar:WallRadius','The radial grid must start at exactly zero.');
            assert(isstruct(wallOps) && isscalar(wallOps) && ...
                all(isfield(wallOps,{'x','Dx','rescaling'})), ...
                'polar:WallOriginalOps','Inject the original Cartesian x, Dx and rescaling.');
            x=wallOps.x(:)';n=numel(x);
            assert(n>=3 && all(isfinite(x)) && all(diff(x)>0) && ...
                isequal(size(wallOps.Dx),[n,n]), ...
                'polar:WallOriginalOps','The original wall x/Dx must have compatible sizes.');
            required={'wallIntegralRadius','referenceWallIntegral', ...
                'referenceWallGradientCentroid','peakPositionRestoringRate'};
            assert(all(isfield(wallOps.rescaling,required)), ...
                'polar:WallReferences','Original I/C references and fixed gauge settings are required.');
            assert(x(1)>=-r(end) && x(end)<=r(end), ...
                'polar:WallCoverage','Polar wall rays must cover the complete original wall domain.');

            [wallValues,signedX,signedValues,originMismatch,fieldOffsetUsed]= ...
                sample_with_offset(field,'fieldOffset','wallOffset',options);
            q=ipm_cr.gauge.observe.wallDiff(wallValues,wallOps.Dx);
            integral=ipm_cr.gauge.observe.integral(q,wallOps,wallOps.rescaling);
            if centerPeak
                anchor=max(q);peak=ipm_cr.gauge.observe.peak(q-anchor,wallOps);
                peak.evaluationAnchor=anchor;
                peak.centeredMaximumCandidateValue=peak.maximumCandidateValue;
                peak.value=peak.value+anchor;
                peak.gridValue=peak.gridValue+anchor;
                peak.maximumCandidateValue=peak.maximumCandidateValue+anchor;
                peak.tieToleranceUsesCenteredValues=true;
            else
                peak=ipm_cr.gauge.observe.peak(q,wallOps);
            end
            centroid=ipm_cr.gauge.observe.centroid(q,wallOps);
            measurement=struct('definition','original_Cartesian_wall_IPC_after_polar_sampling', ...
                'x',x,'wallValues',wallValues,'q',q, ...
                'I',integral.value,'P',peak.value,'C',centroid.value, ...
                'integral',integral,'peak',peak,'centroid',centroid, ...
                'interpolation',method,'dataLinearInterpolation',~strcmp(method,'pchip'), ...
                'radialDimension',radialDimension,'signedWallX',signedX, ...
                'signedWallValues',signedValues,'originMismatch',originMismatch, ...
                'referenceWallIntegral',wallOps.rescaling.referenceWallIntegral, ...
                'referenceWallGradientCentroid',wallOps.rescaling.referenceWallGradientCentroid, ...
                'relativeIntegralDrift',(integral.value-wallOps.rescaling.referenceWallIntegral)/ ...
                    max(abs(wallOps.rescaling.referenceWallIntegral),realmin), ...
                'centroidDisplacement',centroid.value-wallOps.rescaling.referenceWallGradientCentroid, ...
                'fieldOffsetUsed',fieldOffsetUsed,'rate',[]);
            if centerPeak
                measurement.peakEvaluation='constant_shifted_original_global_natural_cubic_spline';
            end
            assert((~isfield(options,'rateFieldOffset') && ~isfield(options,'wallRateOffset')) || ...
                (isfield(options,'rateField') && ~isempty(options.rateField)), ...
                'polar:WallRateOffset','Rate offsets require an actual complete rateField.');
            if isfield(options,'rateField') && ~isempty(options.rateField)
                measurement.rate=measure_rate(options.rateField,options);
            end
            rateEvaluator=[];
            if nargout>1,rateEvaluator=@prepared_rate;end

                function value=prepared_rate(rhs,rateOptions)
                    % The captured measurement is immutable for this invocation of
                    % measure. The caller must create a new closure for a new density.
                    if nargin<2,rateOptions=struct();end
                    value=measurement;value.rate=measure_rate(rhs,rateOptions);
                end
                function rate=measure_rate(rhs,rateOptions)
                    assert(isstruct(rateOptions)&&isscalar(rateOptions), ...
                        'polar:WallOptions','Rate options must be a scalar structure.');
                    assert(isequal(size(rhs),size(field)), ...
                        'polar:WallRateSize','rateField must have the same polar shape as field.');
                    [wallRate,~,~,rateOriginMismatch,rateOffsetUsed]= ...
                        sample_with_offset(rhs,'rateFieldOffset','wallRateOffset',rateOptions);
                    qDot=ipm_cr.gauge.observe.wallDiff(wallRate,wallOps.Dx);
                    iDot=integral.weights*qDot';
                    pDot=peak.weights*qDot(peak.indices)';
                    cDot=centroid.weights*qDot(centroid.indices)';
                    rate=struct('wallValues',wallRate,'qDot',qDot, ...
                        'I_dot',iDot,'P_dot',pDot,'C_dot',cDot, ...
                        'normalized',[iDot/integral.value;pDot/peak.value;cDot], ...
                        'originMismatch',rateOriginMismatch,'fieldOffsetUsed',rateOffsetUsed);
                end

                function [sampled,axis,values,mismatch,used]=sample_with_offset(polarValues,fieldKey,wallKey,sampleOptions)
                    used=isfield(sampleOptions,fieldKey) || isfield(sampleOptions,wallKey);
                    if ~used
                        [sampled,axis,values,mismatch]=sample_wall(polarValues);
                        return;
                    end
                    assert(isfield(sampleOptions,fieldKey) && isfield(sampleOptions,wallKey), ...
                        'polar:WallOffsetPair','Polar and original-wall offsets must be supplied together.');
                    offset=sampleOptions.(fieldKey);wallOffset=sampleOptions.(wallKey);
                    assert(isnumeric(offset) && isreal(offset) && isequal(size(offset),size(polarValues)), ...
                        'polar:WallOffsetShape','The polar offset must have the complete field shape.');
                    assert(isnumeric(wallOffset) && isreal(wallOffset) && isvector(wallOffset) && ...
                        numel(wallOffset)==n,'polar:WallOffsetShape', ...
                        'The exact wall offset must match the original x grid.');
                    [~,axis,values,mismatch]=sample_wall(polarValues);
                    sampled=sample_wall(polarValues-offset)+reshape(wallOffset,1,[]);
                end

                function [sampled,axis,values,mismatch]=sample_wall(polarValues)
                    validateattributes(polarValues,{'numeric'},{'real','2d','nonempty'});
                    if radialDimension==2,polarValues=polarValues';end
                    assert(size(polarValues,1)==numel(r) && size(polarValues,2)>=2, ...
                        'polar:WallFieldSize','Field must contain both theta=0/pi wall rays.');
                    positive=polarValues(:,1);negative=polarValues(:,end);
                    mismatch=abs(positive(1)-negative(1));
                    origin=positive(1)+(negative(1)-positive(1))/2;
                    axis=[-flipud(r(2:end));0;r(2:end)];
                    values=[flipud(negative(2:end));origin;positive(2:end)];
                    sampled=interp1(axis,values,x,method);
                    sampled=reshape(sampled,1,[]);
                end
        end

        function integral = integral(wallGradient,ops,settings)
            %IPM.EVOLVE.WALLGRADIENTINTEGRAL Integrate R_X on the wall over [-L,L].
            %   L=wallIntegralRadius is fixed in rescaled X coordinates. The weights
            %   integrate the piecewise-linear wall-gradient interpolant exactly, including
            %   partial end cells when -L or L is not a mesh node. Weights are rebuilt
            %   after remeshing; the coordinate interval and initial reference are fixed.

            x = reshape(ops.x,1,[]);
            radius = settings.wallIntegralRadius;

            left = x(1:end-1);
            right = x(2:end);
            lower = max(left,-radius);
            upper = min(right,radius);
            active = upper > lower;
            indices = find(active);
            cellWidth = right(active)-left(active);
            clippedWidth = upper(active)-lower(active);
            averageCoordinate = ((lower(active)-left(active)) + ...
                (upper(active)-left(active)))./(2*cellWidth);
            weights = zeros(size(x));
            weights(indices) = clippedWidth.*(1-averageCoordinate);
            weights(indices+1) = weights(indices+1) + ...
                clippedWidth.*averageCoordinate;
            support = weights > 0;
            supportPoints = nnz(support);

            wallGradient = reshape(wallGradient,1,[]);
            value = sum(weights.*wallGradient);
            absoluteValue = sum(weights.*abs(wallGradient));
            condition = value/max(absoluteValue,realmin);
            integral = struct('weights',weights,'value',value, ...
                'radius',radius,'center',0,'support',support, ...
                'supportPoints',supportPoints,'condition',condition, ...
                'absoluteValue',absoluteValue,'meanValue',value/(2*radius));
        end

        function centroid=centroid(values,ops)
            %WALLGRADIENTCENTROID Positive-quadrature centroid of wall R_X squared.
            % On fixed [-L,L], q is sampled by piecewise-linear interpolation at the
            % clipped endpoints and unchanged interior nodes. Positive trapezoidal
            % weights w give E=sum(w*q^2), C=sum(w*x*q^2)/E, and the exact derivative of
            % this discrete observable Cdot=sum(2*w*(x-C)*q*qdot)/E. Endpoint sampling
            % is included in the returned global-node functional. No peak curvature,
            % local branch, time-step, or basin condition is used.
            x=ops.x(:)';q=values(:)';L=1;
            if isfield(ops,'rescaling') && isfield(ops.rescaling,'wallIntegralRadius')
                L=ops.rescaling.wallIntegralRadius;
            end
            inside=find(x>-L & x<L);z=[-L,x(inside),L];n=numel(z);
            B=sparse(n,numel(x));B(1,:)=sample_row(x,-L);B(end,:)=sample_row(x,L);
            for j=1:numel(inside),B(j+1,inside(j))=1;end
            h=diff(z);w=[h(1),h(1:end-1)+h(2:end),h(end)]/2;
            sampled=(B*q')';qScale=max(abs(sampled));
            scaled=sampled/qScale;
            normalizedEnergy=sum(w.*scaled.^2);
            value=sum(w.*z.*scaled.^2)/normalizedEnergy;
            weights=(2*(w.*(z-value).*scaled)/(qScale*normalizedEnergy))*B;
            energyWeights=(2*(w.*sampled))*B;
            indices=find(weights~=0 | energyWeights~=0);
            reference=value;referencePersisted=false;
            if isfield(ops,'rescaling') && isfield(ops.rescaling,'referenceWallGradientCentroid')
                reference=ops.rescaling.referenceWallGradientCentroid;
                referencePersisted=true;
            end
            centroid=struct('definition','fixed_window_wall_R_X_squared_centroid', ...
                'value',value,'energy',sum(sampled.*(w.*sampled)), ...
                'normalizedEnergy',normalizedEnergy,'normalizationScale',qScale, ...
                'degenerateEnergy',qScale==0,'radius',L,'window',[-L,L], ...
                'indices',indices,'weights',weights(indices), ...
                'energyWeights',energyWeights(indices), ...
                'samplePoints',z,'sampleValues',sampled, ...
                'quadratureWeights',w,'sampleMap',B, ...
                'referenceValue',reference,'referencePersisted',referencePersisted, ...
                'quadratureOrder',2);
        end

        function q=wallDiff(values,Dx)
            %WALLDERIVATIVE Apply the original wall derivative to local value differences.
            % Each stencil annihilates constants before multiplication; large platforms
            % cannot produce a derivative from the floating point row sum of Dx.
            persistent previous rows columns weights
            if isempty(previous)||~isequal(previous,Dx)
                [rows,columns,weights]=find(Dx);previous=Dx;
            end
            values=values(:);
            assert(numel(values)==size(Dx,2), ...
                'polar:WallDerivative','The wall data must match the original derivative axis.');
            q=accumarray(rows,weights.*(values(columns)-values(rows)), ...
                [size(Dx,1),1],@sum,0).';
        end

        function peak = peak(values,ops)
        %IPM.EVOLVE.GLOBALSPLINEMAXIMUM Global maximum of a complete-domain C2 spline.
        % Natural boundary conditions are imposed at the actual first/last x nodes.
        % Every node, endpoint, and real stationary point is considered. There is
        % no tracked branch, curvature/positivity floor, or phase/time restriction.
        % Flat maxima and exchanges of the global maximizing branch are allowed.
        % The height of the maximum is a continuous observable of the nodal data.
        % At a tie its derivative need not be unique: returned weights evaluate the
        % selected maximizer, not a unique derivative of the maximum functional.
        % Numerical ties (within peak-scaled roundoff) prefer the location nearest
        % pinX, then the smaller coordinate; the numerical selection gap is exposed.

        x = ops.x(:)'; q = values(:)';
        pinX = 0;
        if isfield(ops,'rescaling') && isfield(ops.rescaling,'pinX')
            pinX = ops.rescaling.pinX;
        end
        g = spline_geometry(x);
        M = zeros(numel(x),1);
        if numel(x) > 2
            M(2:end-1) = g.L'\(g.L\(g.B*q'));
        end
        % Rows: physical coordinate, interval, normalized coordinate, value, flat.
        n = numel(x);
        candidates = [x(:),[1:n-1,n-1]',[zeros(1,n-1),1]',q(:),zeros(n,1)];
        constant = all(q == q(1));
        for i = 1:n-1
            H = g.h(i); m0 = M(i); m1 = M(i+1);
            c0 = q(i+1)-q(i)+H^2*(-2*m0-m1)/6;
            c1 = H^2*m0; c2 = H^2*(m1-m0)/2;
            if constant || all([c2,c1,c0] == 0)
                a = min(x(i+1),max(x(i),pinX));
                t = (a-x(i))/H;
                candidates(end+1,:) = [a,i,t,q(i),1]; %#ok<AGROW>
                continue
            end
            critical = real_quadratic_roots(c2,c1,c0);
            for j = 1:numel(critical)
                t = critical(j);
                % Physical-coordinate rounding can exceed eps(t) when a root lies
                % on a source node. Retain the previous endpoint tolerance repair.
                tolerance = max(128*eps(max(1,abs(t))), ...
                    128*eps(max([1,abs(x(i)),abs(x(i+1))]))/H);
                if t < -tolerance || t > 1+tolerance, continue; end
                t = min(max(t,0),1);
                a = x(i)+H*t;
                if t == 0
                    value = q(i);
                elseif t == 1
                    value = q(i+1);
                else
                    value = (1-t)*q(i)+t*q(i+1)+H^2/6* ...
                        (((1-t)^3-(1-t))*m0+(t^3-t)*m1);
                end
                candidates(end+1,:) = [a,i,t,value,0]; %#ok<AGROW>
            end
        end
        maximumCandidateValue = max(candidates(:,4));
        tieTolerance = 64*eps(max(abs(maximumCandidateValue),realmin));
        tied = candidates(candidates(:,4) >= maximumCandidateValue-tieTolerance,:);
        % This order makes exact/numerical tie selection independent of root order.
        [~,order] = sortrows([abs(tied(:,1)-pinX),tied(:,1)],[1,2]);
        selected = tied(order(1),:);
        a = selected(1); i = selected(2); t = selected(3);
        [w,wx,wxx] = functional_rows(g,i,t);
        indices = find(w ~= 0 | wx ~= 0 | wxx ~= 0);
        value = w(indices)*q(indices)';
        first = wx(indices)*q(indices)';
        second = wxx(indices)*q(indices)';
        if constant
            % These identities are exact for a constant natural spline. Avoid
            % presenting cancellation in a derivative row as physical curvature.
            value = q(1); first = 0; second = 0;
        end
        coordinateTolerance = 256*eps(max([1,abs(a)]));
        tieNonunique = any(abs(tied(:,1)-a) > coordinateTolerance) || ...
            any(tied(:,5) ~= 0);
        [~,node] = min(abs(x-a));
        peak = struct('definition','global_natural_cubic_spline_maximum', ...
            'index',node,'indices',indices,'weights',w(indices), ...
            'firstWeights',wx(indices),'secondWeights',wxx(indices), ...
            'x',a,'value',value,'curvature',second/2, ...
            'stationarityResidual',first,'tieNonunique',logical(tieNonunique), ...
            'valueDerivativeUnique',~tieNonunique, ...
            'derivativeInterpretation','selected_maximizer_evaluation', ...
            'tieTolerance',tieTolerance,'maximumCandidateValue',maximumCandidateValue, ...
            'selectionGap',maximumCandidateValue-value, ...
            'window',x([1,end]),'cellIndex',i,'cellFraction',t, ...
            'gridValue',q(node),'weightCondition',1/sum(abs(w(indices))), ...
            'splineKnots',x,'splineSecondDerivatives',M);
        end

        function [rates,info]=rates(R,r,wallOps,baseEvaluator,Uref,guess,m,observe) %#ok<INUSD>
        %RATES Direct Newton solve of the original I/P/C speed equations.
        % The chosen global spline maximizer supplies its derivative, also at a tie.
        % Residuals and conditioning are observations, not acceptance criteria.
        target=[0;0;wallOps.rescaling.peakPositionRestoringRate* ...
            (m.C-wallOps.rescaling.referenceWallGradientCentroid)];
        evaluations=0;iterations=0;
        z=[guess(1);guess(2)+Uref];
        [g,v,b,J]=probe(z);
        for iteration=1:8
            iterations=iteration;
            point=z-J\g;
            if isequal(point,z),break;end
            z=point;[g,v,b,J]=probe(z);
        end
        condition=rcond(J);
        cw=-v(2);complete=observe(b+cw*R);residual=complete.rate.normalized+target;
        rates=struct('c_l',z(1),'delta',z(2),'c_r',z(2)-Uref,'c_omega',cw,'Uref',Uref);
        info=struct('definition','original_IPC_exact_transport_speed_Jacobian_Newton', ...
            'auditResidual',residual,'rootResidual',g,'rootCondition',condition, ...
            'iterations',iterations,'evaluations',evaluations,'branchJacobianUsed',true);

            function [g,v,b,J]=probe(point)
                evaluations=evaluations+1;
                [b,partials]=baseEvaluator(point(1),point(2));
                observed=observe(b);v=observed.rate.normalized;
                g=[v(1)-v(2);v(3)+target(3)];
                cl=observe(partials.c_l);delta=observe(partials.delta);
                a=cl.rate.normalized;d=delta.rate.normalized;
                J=[a(1)-a(2),d(1)-d(2);a(3),d(3)];
            end
        end
    end
end

function row=sample_row(x,query)
row=sparse(1,numel(x));index=find(x==query,1);
if ~isempty(index),row(index)=1;return;end
left=find(x<query,1,'last');
t=(query-x(left))/(x(left+1)-x(left));
row(left:left+1)=[1-t,t];
end

function g = spline_geometry(x)
persistent cached
if ~isempty(cached) && isequal(cached.x,x), g = cached; return; end
n = numel(x); h = diff(x);
A = spalloc(n-2,n-2,max(0,3*(n-2)));
B = spalloc(n-2,n,max(0,3*(n-2)));
for j = 2:n-1
    row = j-1; hl = h(j-1); hr = h(j);
    A(row,row) = 2*(hl+hr);
    if row > 1, A(row,row-1) = hl; end
    if row < n-2, A(row,row+1) = hr; end
    B(row,j-1:j+1) = [6/hl,-6*(1/hl+1/hr),6/hr];
end
if n > 2, L = chol(A,'lower'); else, L = sparse(0,0); end
g = struct('x',x,'h',h,'B',B,'L',L);
cached = g;
end

function roots = real_quadratic_roots(a,b,c)
scale = max(abs([a,b,c])); roots = [];
if scale == 0, return; end
a = a/scale; b = b/scale; c = c/scale;
if abs(a) <= 64*eps(1)
    if abs(b) > 64*eps(1), roots = -c/b; end
    return
end
discriminant = b*b-4*a*c;
if discriminant < 0
    if discriminant >= -64*eps(1)*(b*b+4*abs(a*c))
        discriminant = 0;
    else
        return
    end
end
signed = 1; if b < 0, signed = -1; end
v = -.5*(b+signed*sqrt(discriminant));
if v == 0, roots = -b/(2*a); else, roots = [v/a,c/v]; end
end

function [w,wx,wxx] = functional_rows(g,index,t)
n = numel(g.x); H = g.h(index);
r = zeros(n,1); r(index:index+1) = [1-t;t];
c = zeros(n,1); c(index:index+1) = H^2/6*[(1-t)^3-(1-t);t^3-t];
w = transpose_row(g,r,c);
r(:) = 0; r(index:index+1) = [-1/H;1/H];
c(:) = 0; c(index:index+1) = H/6*[-3*(1-t)^2+1;3*t^2-1];
wx = transpose_row(g,r,c);
r(:) = 0; c(:) = 0; c(index:index+1) = [1-t;t];
wxx = transpose_row(g,r,c);
end

function row = transpose_row(g,r,c)
if numel(g.x) > 2
    row = (r+g.B'*(g.L'\(g.L\c(2:end-1))))';
else
    row = r';
end
end
