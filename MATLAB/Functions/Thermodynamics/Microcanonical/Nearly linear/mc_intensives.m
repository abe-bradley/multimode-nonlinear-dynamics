function [T,mu,S,J] = mc_intensives(U,P,epsilon)
%MC_INTENSIVES Microcanonical temperature, chemical potential, entropy and means.
%   T, mu and S follow the scalar-expanded size of U and P. Each column
%   of J contains the mean occupations for one state in linear order.

    epsilon = epsilon(:).';

    M = length(epsilon);

    %% Volume and its derivative
    [~,~,S] = mc_weighted_volume(U,P,epsilon,[],[0 0]);
    [~,sign_dV,log_dV] = mc_weighted_volume(U,P,epsilon,[],[1 0]);

    %% Temperature (V is nonnegative; a zero slope gives infinite T)
    T = exp(S - log_dV);
    T(sign_dV<0) = -T(sign_dV<0);
    if any(S==-Inf,'all')
        % V vanishes as a positive power of the distance to the edge.
        zero = S==-Inf & P>0 & isfinite(P) & isfinite(U);
        T(zero & U==min(epsilon).*P) = 0;
        T(zero & U==max(epsilon).*P) = -0.0;
    end

    %% Chemical potential
    mu = (U - (M - 2).*T)./P;

    %% Mean occupations
    if nargout >= 4
        [~,f,d] = degeneracy(epsilon);
        J = zeros(M,numel(T));
        for nn = f
            alpha = zeros(1,M);
            alpha(nn) = 1;
            MM = mc_moments(U,P,epsilon,alpha);
            J(d{nn},:) = repmat(MM(:).',numel(d{nn}),1);
        end
    end
end
