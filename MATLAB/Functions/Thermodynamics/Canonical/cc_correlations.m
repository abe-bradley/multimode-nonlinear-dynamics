function rho = cc_correlations(U,P,epsilon)
%CC_CORRELATIONS Pearson correlations of canonical modal occupations.
%   rho(:,:,k) corresponds to column k of J from CC_INTENSIVES.
%   Constant occupations have undefined correlations, including the diagonal.

    [T,~,~,J] = cc_intensives(U,P,epsilon);
    epsilon = double(epsilon(:).');
    [D,f,d] = degeneracy(epsilon);
    M = numel(epsilon);
    N = numel(f);
    level = zeros(1,M);
    for aa = 1:N
        level(d{f(aa)}) = aa;
    end
    D = D(f).';
    e = epsilon(f).';
    span = max(e)-min(e);
    gap = e.'-e;
    gap(1:N+1:end) = Inf;

    %% Work with power fractions so that rho is independent of the power scale
    p = double(P)+zeros(size(T));
    u = double(U)./p;
    theta = reshape(T./p,1,[]);
    Y = J(f,:)./p(:).';
    [peak,dominant] = max(Y,[],1);
    spacing = min(abs(gap),[],1);
    scale = abs(theta)./spacing(dominant);
    cold = (D(dominant).'==1 & scale<1/(2*(M+40))) | scale<eps/M;
    hot = abs(theta)>=span;
    % Relative cutoffs limit loss of precision to about 4-5 digits.
    tiny = Y<1e-4*peak;
    near = @(a,b) abs(a-b)<1e-5*max(a,b);
    moments = cell(N,N);
    rho = NaN(M,M,numel(T));
    for k = 1:numel(T)
        if T(k)==0 || isinf(T(k))
            % Uniform simplex on the occupied modes only.
            active = J(:,k)>0;
            n = nnz(active);
            if n>1
                rho(active,active,k) = (n*eye(n)-1)/(n-1);
            end
            continue
        end

        g = dominant(k);
        if M==2
            rho(:,:,k) = [1 -1;-1 1];
            continue
        elseif cold(k)
            % At a unique edge the excited occupations are exponentials
            % conditioned on their sum <= 1. The omitted tail through order
            % two is <= 2^(M+1)*exp(-1/(2*scale)), below roundoff here.
            rho(:,:,k) = eye(M);
            if D(g)==1
                r = spacing(g)./abs(gap(level,g));
                rest = level~=g;
                rho(rest,f(g),k) = -r(rest)/norm(r);
                rho(f(g),rest,k) = rho(rest,f(g),k).';
            else
                % At a repeated edge take the limit only below roundoff.
                active = d{f(g)};
                rho(active,active,k) = (D(g)*eye(D(g))-1)/(D(g)-1);
            end
            continue
        end

        %% Distinct levels: <y_i y_j> = (T/P)(<y_i>-<y_j>)/(e_j-e_i)
        y = Y(:,k);
        if hot(k)
            % Near uniformity take the divided difference before summing.
            z = sign(theta(k))*e;
            S = hot_pairs((max(z)-z)/abs(theta(k)),D,M);
        else
            S = (y-y.').*(theta(k)./gap);
            % Resolve isolated close pairs without subtracting nearly equal means.
            [a,b] = find(triu(near(y,y.'),1));
            for nn = 1:numel(a)
                S(a(nn),b(nn)) = direct(a(nn),b(nn),k);
                S(b(nn),a(nn)) = S(a(nn),b(nn));
            end
        end
        C = S-y*y.';
        C(1:N+1:end) = 0;

        %% Within a level, the self moment is twice the distinct-pair moment.
        % Fixed power gives zero covariance row sums, including multiplicities.
        for aa = find(tiny(:,k)).'
            % At a cold edge, recover the tiny covariance with the dominant
            % level from a well-scaled self moment instead of subtracting.
            self = direct(aa,aa,k);
            C(aa,g) = 0;
            C(aa,g) = (D(aa)*y(aa)^2-(D(aa)+1)*self/2-C(aa,:)*D)/D(g);
            C(g,aa) = C(aa,g);
        end
        variance = ((D-1).*y.^2-2*(C*D))./(D+1);
        C(1:N+1:end) = (variance-y.^2)/2;
        sigma = sqrt(variance);
        R = C./(sigma*sigma.');
        page = R(level,level);
        page(1:M+1:end) = 1;
        rho(:,:,k) = page;
    end

    function m = direct(i,j,index)
        % One batched call per ill-conditioned pair, not one fit per state.
        if isempty(moments{i,j})
            if i==j
                use = tiny(i,:);
            else
                use = near(Y(i,:),Y(j,:));
            end
            use = use & ~hot & ~cold;
            alpha = zeros(1,M);
            alpha(f(i)) = 1;
            alpha(f(j)) = alpha(f(j))+1;
            values = zeros(1,numel(T));
            values(use) = cc_moments(u(use),1,epsilon,alpha);
            moments{i,j} = values;
        end
        m = moments{i,j}(index);
    end
end

function S = hot_pairs(z,D,M)
% For the kth first-moment coefficient A, propagate its divided difference
% B_ij = (A_i-A_j)/(z_i-z_j) without division. Here 0<=z<=1, so the
% relative tail after order 18 is bounded by exp(1)/19!.
    N = numel(z);
    A = ones(N,1)/M;
    B = zeros(N,N);
    S = B;
    Z = 1;
    weights = D.*z;
    for k = 1:19
        B = (A+B.*z.')/(M+k);
        S = S+B;
        w = weights.'*A/k;
        Z = Z+w;
        A = (w+z.*A)/(M+k);
    end
    S = (S+S.')/(2*Z);
end
