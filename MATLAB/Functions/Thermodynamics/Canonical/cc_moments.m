function MM = cc_moments(U,P,epsilon,alpha)
%CC_MOMENTS Normalized canonical moment <prod(J.^alpha)>.
%   U and P accept scalar expansion. Repeated energies retain one order
%   per mode. At zero temperature use the occupied eigenspace directly.

    if ~isnumeric(alpha) || ~isvector(alpha) || numel(alpha)~=numel(epsilon) ...
            || ~isreal(alpha) || any(~isfinite(alpha) | alpha<0 | alpha~=fix(alpha))
        error('cc_moments:MomentOrder','Use one nonnegative integer per mode.')
    end
    alpha = double(alpha(:).');
    [T,~,S,J] = cc_intensives(U,P,epsilon);
    if ~any(alpha)
        MM = ones(size(T));
        return
    elseif sum(alpha)==1
        MM = reshape(J(alpha==1,:),size(T));
        return
    end

    %% Normalize in the log domain
    MM = zeros(size(T));
    interior = T~=0;
    if any(interior,'all')
        [~,sg,L] = cc_weighted_volume(U,P,epsilon,alpha,[0 0]);
        if any(sg(interior)~=1 | ~isfinite(L(interior)))
            error('cc_moments:Normalization','Could not resolve the weighted volume.')
        end
        MM(interior) = exp(L(interior)-S(interior));
    end

    %% Uniform simplex within each occupied edge
    if all(interior,'all'), return; end
    epsilon = double(epsilon(:).');
    P = double(P)+zeros(size(T));
    for s=[1 -1]
        idx = 1./T==s*Inf;
        occupied = s*epsilon==min(s*epsilon);
        if ~any(idx,'all') || any(alpha(~occupied)), continue; end
        D = nnz(occupied);
        MM(idx) = exp(sum(alpha)*log(P(idx))+gammaln(D)-gammaln(D+sum(alpha)) ...
            +sum(gammaln(alpha+1)));
    end
end
