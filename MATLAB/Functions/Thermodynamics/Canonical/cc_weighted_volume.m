function [dW,sign_dW,log_dW] = cc_weighted_volume(U,P,epsilon,alpha,dO)
%CC_WEIGHTED_VOLUME Centered canonical weighted volume and its derivatives.
%   omega_alpha = integral prod(J.^alpha)*exp(-lambda1*(epsilon*J-U)) ...
%                         *delta(P-sum(J))*dJ, J >= 0.
%   CC_INTENSIVES fits lambda1 from the unweighted state. dO = [nU nP]
%   differentiates at FIXED lambda1. Both orders default to zero.
%   At a spectral edge the volume has zero limiting measure; fixed-bath
%   derivatives require a finite inverse temperature. P must be positive.

    if nargin<4 || isempty(alpha), alpha = zeros(size(epsilon)); end
    if nargin<5 || isempty(dO), dO = [0 0]; end
    M = numel(epsilon);
    if ~isnumeric(alpha) || ~isreal(alpha) || ~isvector(alpha) ...
            || numel(alpha) ~= M || any(~isfinite(alpha),'all') ...
            || any(alpha < 0 | alpha ~= fix(alpha),'all')
        error('cc_weighted_volume:MomentOrder', ...
            'alpha must contain one nonnegative integer per mode.')
    end
    if ~isnumeric(dO) || ~isreal(dO) || numel(dO) ~= 2 ...
            || any(~isfinite(dO),'all') || any(dO < 0 | dO ~= fix(dO),'all')
        error('cc_weighted_volume:DerivativeOrder', ...
            'dO must contain two nonnegative integer derivative orders [nU nP].')
    end
    alpha = double(alpha(:).');
    dO = double(dO(:).');

    %% Fit the unweighted bath once
    [T,~,S,J] = cc_intensives(U,P,epsilon);
    lambda1 = 1./T;
    if any(dO) && any(~isfinite(lambda1),'all')
        error('cc_weighted_volume:EdgeDerivative','Derivatives require finite inverse temperature.')
    end
    if dO(2)==0 && sum(alpha)<=1
        log_dW = S;
        if any(alpha)
            log_dW = log_dW+log(reshape(J(alpha==1,:),size(T)));
        end
        sign_dW = double(isfinite(log_dW));
    else
        epsilon = double(epsilon(:).');
        u = reshape(double(U)+zeros(size(T)),1,[]);
        p = reshape(double(P)+zeros(size(T)),1,[]);
        [sg,L] = weighted_series(u,p,epsilon,alpha,lambda1(:).',dO(2));
        log_dW = reshape(L,size(T));
        sign_dW = reshape(sg,size(T));
    end
    if dO(1)>0
        sign_dW = sign_dW.*sign(lambda1).^dO(1);
        log_dW = log_dW+dO(1)*log(abs(lambda1));
    end
    dW = sign_dW.*exp(log_dW);
end

function [sg,L] = weighted_series(u,p,epsilon,alpha,lambda1,j)
    [D,f,d] = degeneracy(epsilon);
    e = epsilon;
    for nn=f, e(d{nn}) = epsilon(nn); end
    span = max(e)-min(e);
    r = alpha(:)+1;
    G = sum(r);
    log_A = sum(gammaln(r));
    L = -Inf(size(p));
    sg = zeros(size(p));

    uniform = lambda1==0;
    if j<G
        sg(uniform) = 1;
        L(uniform) = log_A-gammaln(G-j)+(G-1-j)*log(p(uniform));
    end
    t = abs(lambda1).*p*span;
    finite = ~uniform & isfinite(lambda1);
    pole = finite & (t>2048 | j>2);
    for s=[1 -1]
        ii = find(finite & ~pole & sign(lambda1)==s);
        if isempty(ii), continue; end
        origin = min(s*e);
        c = 1-(s*e-origin).'/span;
        limit = max(t(ii));
        K = ceil(limit+10*sqrt(limit+1)+32);

        % Weighted simplex moments. Only the preceding column is needed.
        v = r/G;
        ratio = ones(K+1,1);
        for k=1:K
            ratio(k+1) = c.'*v;
            v = (r+(k/ratio(k+1))*c.*v)/(G+k);
        end

        k = (0:K).';
        offset = cumsum(log(ratio))-gammaln(k+1);
        block = max(1,floor(1e6/(K+1)));
        for first=1:block:numel(ii)
            ix = ii(first:min(first+block-1,end));
            x = t(ix);
            logw = k.*log(x)+offset;
            logw(1,:) = 0;
            scale = max(logw,[],1);
            w = exp(logw-scale);
            if j==0
                q = sum(w,1);
            else
                % Differentiate P^(G-1+k) times the far-edge exponential.
                h = G-1+k;
                z = abs(lambda1(ix)).*p(ix)*max(s*e);
                if j==1
                    factor = h-z;
                    bound = h+abs(z);
                else
                    % Form h(h-1) first: at h=1 even tiny z matters.
                    factor = h.*(h-1)+z.*(z-2*h);
                    bound = h.*(h-1)+abs(z).*(abs(z)+2*h);
                end
                q = sum(w.*factor,1);
                pole(ix) = abs(q)<1e-3*sum(w.*bound,1);
            end
            pole(ix) = pole(ix) | ~isfinite(q) | abs(q)<realmin;
            sg(ix) = sign(q);
            L(ix) = log_A-gammaln(G)+(G-1-j)*log(p(ix)) ...
                +lambda1(ix).*(u(ix)-s*origin*p(ix))+(scale-x)+log(abs(q));
        end
    end

    % Very cold states, higher derivatives, and unresolved cancellation.
    if ~any(pole), return; end
    g = zeros(size(e));
    for nn=f
        g(nn) = D(nn)+sum(alpha(d{nn}));
    end
    [~,sign_w,log_w,reliable] = cc_weights(epsilon,g);
    for k=find(pole)
        [sg(k),L(k),ok] = weighted_sum(u(k),p(k),epsilon,[0 j],lambda1(k),g,f,sign_w,log_w,log_A);
        if ~reliable || ~ok || (j==0 && sg(k)<=0)
            [sg(k),L(k)] = weighted_sum_vpa(u(k),p(k),epsilon,[0 j],lambda1(k),alpha,g,f);
        end
    end
end

function [s,l,reliable] = weighted_sum(U,P,epsilon,dO,lambda1,g,f,sign_w,log_w,log_A)
    g_tot = sum(g);
    nU = dO(1);
    nP = dO(2);
    log_positive = -Inf;
    log_negative = -Inf;

    % Differentiating the displayed sum by the product rule gives
    %
    % A*sum W_nm*lambda1^(m-g+nU)*exp(lambda1*(U-epsilon_n*P))
    %       *sum_j binom(nP,j)*P^(m-1-j)/(m-1-j)!
    %              *(-lambda1*epsilon_n)^(nP-j).
    %
    % With dO=[0 0], only j=0 remains: exactly the notes' equation.
    for nn = f
        exponent = lambda1*(U - epsilon(nn)*P);
        for mm = 1:g(nn)
            if sign_w(nn,mm) == 0
                continue
            end
            power_lambda = mm - g_tot + nU;
            coefficient_sign = sign_w(nn,mm)*sign(lambda1)^power_lambda;
            coefficient_log = log_A + log_w(nn,mm) ...
                + power_lambda*log(abs(lambda1)) + exponent;

            for jj = 0:min(nP,mm-1)
                power_P = mm - 1 - jj;
                power_exp = nP - jj;
                if (P == 0 && power_P > 0) || (epsilon(nn) == 0 && power_exp > 0)
                    continue
                end
                term_sign = coefficient_sign;
                term_log = coefficient_log + gammaln(nP+1) ...
                    - gammaln(jj+1) - gammaln(nP-jj+1) - gammaln(mm-jj);
                if power_P > 0
                    term_log = term_log + power_P*log(P);
                end
                if power_exp > 0
                    term_sign = term_sign*sign(-lambda1)^power_exp ...
                        * sign(epsilon(nn))^power_exp;
                    term_log = term_log + power_exp ...
                        *(log(abs(lambda1)) + log(abs(epsilon(nn))));
                end
                if term_sign > 0
                    log_positive = logaddexp(log_positive,term_log);
                else
                    log_negative = logaddexp(log_negative,term_log);
                end
            end
        end
    end
    [s,l,reliable] = resolve_signed_logs(log_positive,log_negative);
end

function [s,l] = weighted_sum_vpa(U,P,epsilon,dO,lambda1,alpha,g,f)
% Retry the same repeated-pole equation, not a different integral formula.
    if exist('vpa','file') ~= 2
        error('cc_weighted_volume:SymbolicRequired', ...
            ['Cancellation in the weighted-volume sum is unresolved. ' ...
             'Symbolic Math Toolbox is required for adaptive precision.'])
    end
    old_digits = digits;
    cleanup = onCleanup(@() digits(old_digits));
    g_tot = sum(g);
    span = max(epsilon(f))-min(epsilon(f));
    if P > 0 && span > 0
        smallness = max(0,-(log10(abs(lambda1))+log10(P)+log10(span)));
    else
        smallness = 0;
    end
    precision = max(64,ceil((g_tot+dO(2))*smallness)+32);
    previous_sign = NaN;
    previous_log = NaN;

    for attempt = 1:4
        digits(precision);
        e = vpa(sym(epsilon,'f'));
        u = vpa(sym(U,'f'));
        p = vpa(sym(P,'f'));
        lambda = vpa(sym(lambda1,'f'));
        A = prod(factorial(sym(alpha)));
        w = cc_weights(e,g);
        value = vpa(0);

        for nn = f
            for mm = 1:g(nn)
                polynomial = vpa(0);
                for jj = 0:min(dO(2),mm-1)
                    binomial = factorial(sym(dO(2))) ...
                        /(factorial(sym(jj))*factorial(sym(dO(2)-jj)));
                    polynomial = polynomial + binomial*p^(mm-1-jj) ...
                        /factorial(sym(mm-1-jj))*(-lambda*e(nn))^(dO(2)-jj);
                end
                value = value + A*w(nn,mm)*lambda^(mm-g_tot+dO(1)) ...
                    * polynomial*exp(lambda*(u-e(nn)*p));
            end
        end
        s = double(sign(value));
        if s == 0
            l = -Inf;
        else
            l = double(log(abs(value)));
        end
        positive_volume = isequal(dO,[0 0]) && P > 0;
        if s == previous_sign && (~positive_volume || s > 0) ...
                && (l == previous_log || abs(l-previous_log) < 1e-12)
            return
        end
        previous_sign = s;
        previous_log = l;
        precision = 2*precision;
    end
    error('cc_weighted_volume:PrecisionConvergence', ...
        'The weighted-volume sum did not converge under adaptive precision.')
end

function value = logaddexp(a,b)
    if a == -Inf
        value = b;
    elseif b == -Inf
        value = a;
    elseif a == Inf || b == Inf
        value = Inf;
    else
        largest = max(a,b);
        value = largest + log1p(exp(min(a,b)-largest));
    end
end

function [s,l,reliable] = resolve_signed_logs(positive,negative)
    if positive == -Inf && negative == -Inf
        s = 0;
        l = -Inf;
        reliable = true;
    elseif positive == negative || isnan(positive) || isnan(negative)
        s = 0;
        l = -Inf;
        reliable = false;
    else
        larger = max(positive,negative);
        smaller = min(positive,negative);
        s = 2*(positive > negative)-1;
        l = larger + log(-expm1(smaller-larger));
        reliable = ~isfinite(smaller) || larger-smaller >= 1e-3;
    end
end
