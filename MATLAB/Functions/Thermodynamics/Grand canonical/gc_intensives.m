function [T,mu,S,J] = gc_intensives(U,P,epsilon)
    epsilon = epsilon(:);
    M = length(epsilon);
    low = min(epsilon);
    high = max(epsilon);

    %% Energy per unit power
    if ~isscalar(U) && ~isscalar(P) && ~isequal(size(U),size(P))
        error('gc_intensives:InputSize','U and P must be scalars or arrays of equal size.')
    end
    u = U./P;
    tol = 32*eps(max(abs(u),max(abs(epsilon))));
    if any(P<=0 | u<low-tol | u>high+tol,'all')
        error('gc_intensives:EnergySupport','Require P > 0 and min(epsilon) <= U/P <= max(epsilon).')
    end
    u(U==low.*P | u<low) = low;
    u(U==high.*P | u>high) = high;
    P = P+zeros(size(u));

    %% Start at infinite temperature
    T = Inf(size(u));
    J = repmat(P(:).'/M,M,1);

    %% Temperature and Rayleigh-Jeans occupations
    for ii = 1:numel(u)
        d = epsilon-u(ii);
        delta = mean(d);

        if low==high
            T(ii) = NaN;
        elseif u(ii)==low || u(ii)==high
            T(ii) = sign(delta)*0;
            J(:,ii) = (d==0)*P(ii)/nnz(d==0);
        elseif abs(delta)>8*eps(high-low)
            % a is the signed distance from the occupied edge.
            a = -min(d);
            if delta<0, a = -max(d); end

            % With x = P*a/(M*T), the first pole is at x = 1.
            F = @(x) sum(d./(a+x*d));
            x = fzero(F,[eps 1-0.5/M]);

            T(ii) = P(ii)*a/(M*x);
            J(:,ii) = (P(ii)/M)*(a./(a+x*d));
        end
    end

    %% Chemical potential and entropy
    mu = u-M*(T./P);
    if low>0 || high<0
        % The harmonic mean gives exactly zero chemical potential.
        mu(u==M/sum(1./epsilon) & isfinite(T) & T~=0) = 0;
    end
    S = reshape(M+sum(log(J),1),size(u));
end
