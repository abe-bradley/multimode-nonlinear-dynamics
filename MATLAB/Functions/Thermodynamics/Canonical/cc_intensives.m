function [T,mu,S,J] = cc_intensives(U,P,epsilon)
%CC_INTENSIVES Canonical state at fixed power and prescribed mean energy.
%   T, mu and S follow the scalar-expanded size of U and P. Column k of J
%   contains the mean occupations for the kth state in linear order.
%   S is the log of the centered ordinary volume, not the partition.
%   The uniform simplex has T=Inf; the spectral edges have T=+0 and -0.

    persistent state solution
    %% Inputs
    if ~isnumeric(epsilon) || ~isvector(epsilon) || isempty(epsilon) ...
            || ~isreal(epsilon) || any(~isfinite(epsilon),'all')
        error('cc_intensives:Spectrum', ...
            'epsilon must be a nonempty, finite, real numeric vector.')
    end
    epsilon = double(epsilon(:).');
    if ~isnumeric(U) || isempty(U) || ~isreal(U) ...
            || any(~isfinite(U),'all') || ~isnumeric(P) || isempty(P) ...
            || ~isreal(P) || any(~isfinite(P),'all') || any(P <= 0,'all')
        error('cc_intensives:State', ...
            'U must be finite and real, and P must be finite and positive.')
    end
    if ~isscalar(U) && ~isscalar(P) && ~isequal(size(U),size(P))
        error('cc_intensives:InputSize', ...
            'U and P must be scalars or arrays of equal size.')
    end
    U = double(U);
    P = double(P);
    if ~isempty(state) && isequal(U,state.U) && isequal(P,state.P) && isequal(epsilon,state.epsilon)
        [T,mu,S,J] = solution{:};
        return
    end
    ratio = U./P;
    shape = size(ratio);
    u = ratio(:).';
    p = reshape(P+zeros(shape),1,[]);
    if numel(u)>=64
        [u,~,inverse] = unique(u);
    else
        inverse = 1:numel(u);
    end

    %% Spectrum and support
    M = numel(epsilon);
    [~,f,d] = degeneracy(epsilon);
    if isscalar(f)
        error('cc_intensives:IndeterminateTemperature','One level cannot determine T.')
    end
    low = min(epsilon);
    high = max(epsilon);
    span = high-low;
    if any(~isfinite(span*p) | span*p==0)
        error('cc_intensives:EnergyScale','P times the spectral span is out of range.')
    end
    tol = 32*eps(max(abs(u),max(abs(epsilon))));
    if any(~isfinite(u) | u<low-tol | u>high+tol)
        error('cc_intensives:EnergySupport','U/P lies outside the spectrum.')
    end
    u = min(high,max(low,u));

    % The Boltzmann weights use the first energy of each group. The
    % measured mean uses all original levels, including small splittings.
    rep = epsilon;
    for nn = f
        rep(d{nn}) = epsilon(nn);
    end

    %% Fit b = lambda1*P*span on the two temperature branches
    b = zeros(size(u));
    Y = zeros(M,numel(u));
    logV = -gammaln(M)*ones(size(u));
    % Subtract the common origin before taking any averages.
    delta = ((u-low)-mean(epsilon-low))/span;
    middle = abs(delta)<=8*eps(1) & u>low & u<high;
    Y(:,middle) = 1/M;
    for s = [1 -1]
        edge = min(s*epsilon);
        occupied = s*epsilon==edge;
        atEdge = s*u==edge;
        if any(atEdge) && any(occupied~=(s*rep==min(s*rep)))
            error('cc_intensives:UnresolvedSpectralEdge','The edge splits a grouped energy level.')
        end
        b(atEdge) = s*Inf;
        Y(occupied,atEdge) = 1/nnz(occupied);
        logV(atEdge) = -Inf;

        idx = find(~middle & u>low & u<high & s*delta<0);
        if isempty(idx), continue; end
        q = (s*rep-min(s*rep))/span;
        r = (s*epsilon-edge)/span;
        if numel(f)<M
            for nn=f, r(d{nn}) = mean(r(d{nn})); end
        end
        target = (s*u(idx)-edge)/span-min(r);
        r = r-min(r);
        if any(target<=0)
            error('cc_intensives:UnresolvedEnergy','Mean energy splits a grouped level.')
        end

        % The excited-mode mean is bounded by sum(r./q)/abs(b).
        upper = sum(r(q>0)./q(q>0))./target;
        limit = min(2048,max(upper));
        model = coefficients(q,r,limit);
        cold = false(size(idx));
        if any(upper>limit)
            cold = s*delta(idx)<energy(model,limit);
        end
        if any(cold)
            [x,Y(:,idx(cold)),L] = cold_solve(s*rep,r,span,target(cold),limit,upper(cold));
            b(idx(cold)) = s*x;
            logV(idx(cold)) = L+x.*((s*u(idx(cold))-min(s*rep))/span);
        end

        % Bound the size of the Poisson-weight matrix on large grids.
        active = find(~cold);
        block = max(1,floor(1e6/numel(model.k)));
        for first = 1:block:numel(active)
            ii = active(first:min(first+block-1,end));
            jj = idx(ii);
            x = invert(model,s*delta(jj),target(ii),min(upper(ii),limit));
            [~,~,Y(:,jj),logQ] = energy(model,x);
            b(jj) = s*x;
            logV(jj) = logQ-gammaln(M)+x.*((s*u(jj)-min(s*rep))/span);
        end
    end

    %% Restore power and original state ordering
    S = reshape((M-1)*log(p)+reshape(logV(inverse),1,[]),shape);
    J = Y(:,inverse).*p;
    T = reshape((span*p)./reshape(b(inverse),1,[]),shape);
    mu = ratio-(M-1)*(T./P);
    if any(~isfinite(Y),'all') || any(~isfinite(logV(~isinf(b)))) || ...
            max(abs(sum(Y,1)-1))>1e-10 || ...
            max(abs((epsilon-low)*Y-(u-low)))/span>1e-10
        error('cc_intensives:Convergence','The fitted state fails energy or power conservation.')
    end
    if numel(J)<=1e6
        state = struct('U',U,'P',P,'epsilon',epsilon);
        solution = {T,mu,S,J};
    end
end

function x = invert(model,delta,target,hi)
    lo = zeros(size(hi));
    % Interpolation only seeds the solve; each state must pass its residual.
    if numel(hi)>=32
        nodes = expm1(linspace(0,log1p(max(hi)),33));
        nodes(end) = max(hi);
        values = energy(model,nodes);
        if all(diff(values)<0)
            x = interp1(values,nodes,max(delta,values(end)),'pchip');
            x = min(hi,max(0,x));
        else
            x = hi/2;
        end
    else
        x = min(hi,model.upper*(-delta)./(target*model.center));
    end
    active = 1:numel(x);
    for steps = 1:75
        [value,slope] = energy(model,x(active));
        F = value-delta(active);
        finished = abs(F)<=5e-14*abs(delta(active)) & x(active)>0;
        if all(finished), return; end
        active = active(~finished);
        F = F(~finished);
        slope = slope(~finished);
        upper = active(F<0);
        lower = active(F>=0);
        lo(lower) = x(lower);
        hi(upper) = x(upper);
        next = x(active)-F./slope;
        safe = slope<0 & next>lo(active) & next<hi(active);
        next(~safe) = (lo(active(~safe))+hi(active(~safe)))/2;
        x(active) = next;
    end
    error('cc_intensives:Convergence','Root iteration limit reached.')
end

function model = coefficients(q,r,limit)
% q = Boltzmann energies measured from the favored edge in units of span.
% r = energies used to check the reported mean, normally identical to q.
% Column k+1 is E[y X^k]/E[X^k] for X=(1-q)'*y. Keeping it normalized
% prevents underflow even when the original coefficients are subnormal.
    q = q(:);
    r = r(:);
    c = 1-q;
    M = numel(q);
    K = ceil(limit + 10*sqrt(limit+1) + 32);
    A = zeros(M,K+2);
    A(:,1) = 1/M;
    ratio = zeros(1,K+1);
    for k = 1:K+1
        previous = A(:,k);
        ratio(k) = c.'*previous;
        A(:,k+1) = (1+(k/ratio(k))*c.*previous)/(M+k);
    end
    % E[X^(k+1)]/E[X^k] converts the next column to the same scale.
    center = mean(r);
    centered = (r-center).'*A;
    centered(1) = 0;
    model.sums = [ones(1,K+1);centered(1:end-1);ratio;ratio.*centered(2:end)];
    model.A = A(:,1:end-1);
    model.k = (0:K).';
    model.offset = [0;cumsum(log(ratio(1:K).'))]-gammaln(model.k+1);
    model.center = center;
    model.limit = limit;
    model.upper = sum(r(q>0)./q(q>0));
end

function [shifted,deriv,Y,logQ] = energy(model,x)
% x is a row of nonnegative dimensionless inverse temperatures.
% logQ is relative to the uniform simplex and the favored energy origin.
    if any(x > model.limit*(1+1e-13) | x < 0)
        error('cc_intensives:Bracket','Trial outside prepared series range.')
    end
    logw = model.k.*log(x)+model.offset;
    logw(1,:) = 0;
    scale = max(logw,[],1);
    W = exp(logw-scale);
    rows = model.sums*W;
    shifted = rows(2,:)./rows(1,:);
    if nargout > 1
        deriv = (rows(4,:)-shifted.*rows(3,:))./rows(1,:);
    end
    if nargout > 2
        Y = (model.A*W)./rows(1,:);
        logQ = log(rows(1,:))+(scale-x);
    end
end

function [x,Y,L] = cold_solve(e,r,span,target,lo,hi)
% At very low temperatures use only the ordinary and first-order poles.
% Their coefficients are shared by every root on this branch.
    [D,f,d] = degeneracy(e);
    G = repmat(D(f).',1,numel(f)+1)+[zeros(numel(f),1) eye(numel(f))];
    C = cell(1,size(G,2));
    for k=1:numel(C)
        orders = zeros(size(e));
        orders(f) = G(:,k);
        [~,sg,lg,ok] = cc_weights(e,orders);
        if ~ok, continue; end
        [i,m] = find(sg~=0);
        ix = sub2ind(size(sg),i,m);
        C{k} = [sg(ix) lg(ix)-gammaln(m) m-sum(orders) reshape(e(i)-min(e),[],1)];
    end
    x = hi;
    Y = zeros(numel(e),numel(x));
    L = zeros(size(x));
    for k = 1:numel(x)
        [F,Y(:,k),L(k)] = residual(hi(k),target(k));
        if abs(F)<=1e-12*target(k), continue; end
        x(k) = fzero(@(v) residual(v,target(k)),[lo hi(k)*(1+1e-9)]);
        [~,Y(:,k),L(k)] = residual(x(k),target(k));
    end

    function [F,y,logZ] = residual(t,u)
        logs = zeros(1,numel(C));
        for j=1:numel(C)
            c = C{j};
            if ~isempty(c)
                z = c(:,2)+c(:,3)*log(t/span)-c(:,4)*(t/span);
                v = c(:,1).*exp(z-max(z));
                if sum(v)>1e-3*sum(abs(v))
                    logs(j) = max(z)+log(sum(v));
                    continue
                end
            end
            % Nearly coincident poles can still cancel at low temperature.
            orders = zeros(size(e));
            orders(f) = G(:,j);
            logs(j) = cold_log(e,orders,t/span);
        end
        logZ = logs(1);
        y = zeros(numel(e),1);
        for j=1:numel(f)
            y(d{f(j)}) = exp(logs(j+1)-logZ);
        end
        F = r*y-u;
    end
end

function L = cold_log(e,g,beta)
% The (1,end) entry of a bidiagonal exponential is the simplex integral
% with each node repeated g times, multiplied by scale^(sum(g)-1).
    r = beta*repelem(e-min(e),g);
    scale = exp(mean(log1p(r)));
    A = diag(-r)+diag(scale*ones(1,numel(r)-1),1);
    F = expm(A);
    if F(1,end)>realmin && isfinite(F(1,end))
        L = log(F(1,end))-(numel(r)-1)*log(scale);
        return
    end

    previous = NaN;
    old = digits;
    restore = onCleanup(@() digits(old));
    for precision = [64 128 256 512]
        digits(precision);
        z = vpa(sym(e,'f'));
        b = vpa(sym(beta,'f'));
        w = cc_weights(z,g);
        value = vpa(0);
        for n=find(g)
            for m=1:g(n)
                value = value+w(n,m)*b^(m-sum(g))*exp(-b*(z(n)-min(z)))/factorial(sym(m-1));
            end
        end
        if isAlways(value>0)
            L = double(log(value));
            if abs(L-previous)<1e-11, return; end
            previous = L;
        end
    end
    error('cc_intensives:Precision','Could not resolve the cold-state pole sum.')
end
