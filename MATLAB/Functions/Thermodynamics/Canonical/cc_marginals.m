function [x,rho] = cc_marginals(k,x,U,P,epsilon)
%CC_MARGINALS Canonical probability density of occupation J_k.
%   P is scalar. For one U, rho follows the retained grid x in [0,P].
%   For a vector U, each row of rho is one state. Normalization is analytic
%   even on a partial grid. Slices always use the full state's temperature.

    narginchk(5,5);
    if ~isscalar(P) || ~isvector(U)
        error('cc_marginals:BatchSize','U must be a scalar or vector and P a scalar.')
    end
    M = numel(epsilon);
    if ~isnumeric(k) || ~isreal(k) || ~isscalar(k) || ~isfinite(k) ...
            || k ~= fix(k) || k < 1 || k > M
        error('cc_marginals:Mode','k must be an integer mode index from 1 to M.')
    end
    k = double(k);
    if ~isnumeric(x) || ~isreal(x) || (~isvector(x) && ~isempty(x)) ...
            || any(~isfinite(x),'all')
        error('cc_marginals:Grid','x must be a finite, real numeric vector.')
    end
    x = double(x(x >= 0 & x <= P));
    [T,~,S] = cc_intensives(U,P,epsilon);
    epsilon = double(epsilon(:).');
    U = double(U(:));
    P = double(P);
    lambda1 = 1./T(:);
    rho = zeros(numel(U),numel(x));
    grid = x(:).';
    p = P-grid;

    %% Keep the parent spectrum's representatives when removing mode k
    [~,f,d] = degeneracy(epsilon);
    e = epsilon;
    for nn=f, e(d{nn}) = epsilon(nn); end
    ek = e(k);
    e(k) = [];
    uniform = lambda1==0;
    if any(uniform)
        rho(uniform,:) = repmat(simplex_density(M,P,grid),nnz(uniform),1);
    end

    for s=[1 -1]
        edge = lambda1==s*Inf;
        if any(edge)
            occupied = s*epsilon==min(s*epsilon);
            D = nnz(occupied);
            if ~occupied(k) || D==1
                error('cc_marginals:SingularDistribution', ...
                    'This occupation is deterministic at the spectral edge.')
            end
            rho(edge,:) = repmat(simplex_density(D,P,grid),nnz(edge),1);
        end
        ii = isfinite(lambda1) & s*lambda1>0;
        if ~any(ii) || isempty(grid), continue; end

        %% omega(U-epsilon_k*x,P-x;lambda1) / omega(U,P;lambda1)
        % Subtract the parent origin before multiplying by inverse temperature.
        base = min([s*ek s*e]);
        gap = (s*ek-base)*grid+(min(s*e)-base)*p;
        b = abs(lambda1(ii));
        L = b.*(s*U(ii)-base*P)-reshape(S(ii),[],1)-b*gap;
        if M>2
            L = L+(M-2)*log(p)-gammaln(M-1)+slice_series(s*e,b*p);
        end
        rho(ii,:) = exp(L);
    end
    if isscalar(U), rho = reshape(rho,size(x)); end
end

function L = slice_series(e,b)
% Log of the normalized simplex integral at scaled inverse powers b.
    L = zeros(size(b));
    span = max(e)-min(e);
    if span==0, return; end
    M = numel(e);
    x = b(:).'*span;
    cold = x>2048;
    ii = find(x>0 & ~cold);
    if ~isempty(ii)
        t = max(x(ii));
        K = ceil(t+10*sqrt(t+1)+32);
        c = 1-(e(:)-min(e))/span;
        v = ones(M,1)/M;
        ratio = ones(K+1,1);
        for k=1:K
            ratio(k+1) = c.'*v;
            v = (1+(k/ratio(k+1))*c.*v)/(M+k);
        end
        k = (0:K).';
        offset = cumsum(log(ratio))-gammaln(k+1);
        block = max(1,floor(1e6/(K+1)));
        for first=1:block:numel(ii)
            ix = ii(first:min(first+block-1,end));
            logw = k.*log(x(ix))+offset;
            scale = max(logw,[],1);
            L(ix) = (scale-x(ix))+log(sum(exp(logw-scale),1));
        end
    end
    if ~any(cold), return; end

    % Reuse one set of pole coefficients over the entire slice grid.
    [D,f] = degeneracy(e);
    g = zeros(size(e));
    g(f) = D(f);
    [~,sg,lg,ok] = cc_weights(e,g);
    [n,m] = find(sg~=0);
    a = sub2ind(size(sg),n,m);
    for i=find(cold)
        z = lg(a)-gammaln(m)+(m-M)*log(b(i))-b(i)*reshape(e(n)-min(e),[],1);
        w = sg(a).*exp(z-max(z));
        if ok && sum(w)>1e-3*sum(abs(w))
            L(i) = gammaln(M)+max(z)+log(sum(w));
        else
            % A bidiagonal exponential gives the same simplex integral
            % without signed residues when cold poles nearly coincide.
            r = b(i)*(e-min(e));
            scale = exp(mean(log1p(r)));
            A = diag(-r)+diag(scale*ones(1,M-1),1);
            F = expm(A);
            L(i) = gammaln(M)+log(F(1,M))-(M-1)*log(scale);
        end
    end
end

function rho = simplex_density(D,P,x)
% One coordinate of the uniform D-mode power simplex, including endpoints.
    if D == 2
        rho = ones(size(x))/P;
        return
    end
    rho = zeros(size(x));
    interior = x < P;
    rho(interior) = exp(log(D-1)-log(P) ...
        + (D-2)*(log(P-x(interior))-log(P)));
end
