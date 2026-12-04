function volume = volume_estimator(J,epsilon)
%VOLUME_ESTIMATOR Effective occupation volume from cross-launch pair spread.
%   V = VOLUME_ESTIMATOR(J,EPSILON) takes nonnegative modal occupations in
%   modes-by-steps-by-launches order and one linear eigenvalue per mode.
%   Supply the propagation window to measure, for example
%       V = volume_estimator(J.full(:,I_end,:),sysk.full.epsilon);
%
%   V is the Euclidean (M-2)-dimensional volume of the nonnegative slice at
%   the observed mean power and linear energy, multiplied by the ratio of
%   transported robust pair spread to the spread of matched uniform samples.
%   It measures the typical extent of the ensemble in occupation units.
%   At least three modes, two distinct eigenvalues, two launches and M-1
%   observations are required. Sampling uses fixed local random streams.
%   The uniform calibration can vary slightly with MATLAB's thread count.

    validateattributes(J,{'numeric'},{'real','finite','nonnegative','nonempty'},mfilename,'J');
    [modes,steps,launches] = size(J);
    validateattributes(epsilon,{'numeric'},{'real','finite','vector','numel',modes},mfilename,'epsilon');
    e = double(epsilon(:));
    if ndims(J) > 3 || modes < 3 || launches < 2 || steps*launches < modes-1
        error('volume_estimator:Shape', ...
            'Use modes-by-steps-by-launches occupations with at least 3 modes, 2 launches and M-1 observations.');
    end
    if max(e) == min(e)
        error('volume_estimator:Spectrum','Power and energy must give two independent constraints.');
    end
    % Subtracting a common eigenvalue offset changes U by a multiple of P.
    % Keep the energy differences accurate for spectra far from zero.
    if min(e) > 0 || max(e) < 0
        e = e - (min(e)/2 + max(e)/2);
    end

    X = reshape(double(J),modes,[]).';
    power = mean(sum(X,2));
    if power == 0
        volume = 0;
        return
    end
    energyPerPower = mean(X*e)/power;
    [slice,logUnitVolume] = reference_slice(e,energyPerPower);
    if logUnitVolume == -Inf
        volume = 0;
        return
    end

    % A common change to unit mean power cancels in the spread ratio.
    X = X/power;
    centeredE = e-mean(e);
    normals = [centeredE/max(abs(centeredE)),ones(modes,1)];
    basis = null(normals.');
    Y = transport(X*basis,X*normals,steps,launches);
    measured = log_mean_spread(pair_spreads(Y,steps,launches));
    if measured == -Inf
        volume = 0;
        return
    end

    controls = zeros(3,4);
    for bank = 1:4
        uniform = sample_slice(slice,steps*launches,620100+bank);
        % All uniform visits already lie on the same energy and power slice.
        controls(:,bank) = pair_spreads(uniform*basis,steps,launches);
    end
    reference = log_mean_spread(controls(:));
    if ~isfinite(reference)
        error('volume_estimator:ReferenceRank','The sampled reference has singular pair scatter.');
    end
    volume = exp(logUnitVolume + (modes-2)*log(power) + measured - reference);
end

function Y = transport(Y,z,steps,launches)
% Translate each visit to the mean (energy,power) using other launches' slopes.
    groups = min(5,launches);
    fold = repelem(mod((0:launches-1)',groups)+1,steps);
    target = mean(z,1);
    original = Y;
    for g = 1:groups
        test = fold == g;
        A = z(~test,:);
        scale = std(A,0,1);
        use = scale > 128*eps(max(1,max(abs(A),[],1)));
        if any(use)
            A = (A(:,use)-mean(A(:,use),1))./scale(use);
            B = original(~test,:);
            slopes = pinv(A)*(B-mean(B,1));
            Y(test,:) = original(test,:) - ((z(test,use)-target(use))./scale(use))*slopes;
        end
    end
end

function logs = pair_spreads(Y,steps,launches)
% Anchor every visit equally and sample its partner from another launch.
    n = steps*launches;
    anchor = repmat((1:n)',ceil(80000/n),1);
    partner = zeros(size(anchor));
    logs = zeros(3,1);
    for draw = 1:3
        stream = RandStream('mt19937ar','Seed',732929+draw);
        for first = 1:6000:numel(anchor)
            rows = first:min(first+5999,numel(anchor));
            launch = randi(stream,launches-1,numel(rows),1);
            launch = launch + (launch >= ceil(anchor(rows)/steps));
            partner(rows) = steps*(launch-1) + randi(stream,steps,numel(rows),1);
        end
        logs(draw) = log_scatter_volume((Y(anchor,:)-Y(partner,:))/sqrt(2));
    end
end

function value = log_scatter_volume(D)
% Student-t scatter (nu = 4) of symmetrized pair differences, centered at zero.
% Its dimension-dependent Gaussian calibration cancels in the matched ratio.
    [n,d] = size(D);
    nu = 4;
    [R,flag] = chol((D.'*D)/n);
    if flag || rcond(R) < sqrt(eps)
        if rank(D) < d
            value = -Inf;
            return
        end
        % QR avoids squaring the condition number of a thin full-rank cloud.
        [~,R] = qr(D/sqrt(n),0);
    end
    for it = 1:80
        radius2 = sum((D/R).^2,2);
        if nnz(radius2) <= n*d/(nu+d)
            value = -Inf;
            return
        end
        scale = 1;
        for k = 1:8
            den = nu*scale + radius2;
            residual = mean(radius2./den) - d/(nu+d);
            scale = max(.05*scale,scale + residual/mean(nu*radius2./den.^2));
            if abs(residual) < 1e-9, break; end
        end
        weights = (nu+d)./(nu+radius2/scale);
        next = (D.'*(D.*weights))/n;
        delta = norm((R.'\next)/R-eye(d),'fro')/sqrt(d);
        [R,flag] = chol((next+next.')/2);
        if flag
            [~,R] = qr(D.*sqrt(weights/n),0);
        end
        if delta < 1e-6
            value = sum(log(abs(diag(R))));
            return
        end
    end
    error('volume_estimator:Convergence','The robust pair scatter did not converge.');
end

function value = log_mean_spread(logs)
    peak = max(logs);
    value = peak;
    if isfinite(peak)
        value = peak + log(mean(exp(logs-peak)));
    end
end

function [s,logVolume] = reference_slice(e,E)
% At unit power, each slice vertex is a pure on-energy mode or a mixture
% of one lower and one higher mode. Monotone paths through these mixtures
% give the staircase triangulation of the slice.
    M = numel(e);
    d = M-2;
    tol = 32*eps(max(e)-min(e));
    gap = e-E;
    below = find(gap < -tol);
    above = find(gap > tol);
    on = find(abs(gap) <= tol);
    nl = numel(below); nh = numel(above);
    s = struct();
    if nl == 0 || nh == 0
        logVolume = -Inf;
        if numel(on) == d+1
            % A spectral endpoint of multiplicity M-1 is a full-size face.
            s.vertices = eye(M);
            s.paths = on.';
            s.edges = [0;1];
            logVolume = log(d+1)/2-gammaln(d+1);
        end
        return
    end

    [low,high] = ndgrid(below,above);
    low = low(:); high = high(:);
    fraction = (e(high)-E)./(e(high)-e(low));
    low = [low;on]; high = [high;on]; fraction = [fraction;ones(size(on))];
    nv = numel(low); row = (1:nv)';
    s.vertices = zeros(nv,M);
    s.vertices(row+(high-1)*nv) = 1-fraction;
    s.vertices(row+(low-1)*nv) = fraction;
    s.onVertices = nl*nh + (1:numel(on));
    edges = nl+nh-2;

    % Small slices use the benchmark's exact QR weights and seeded ordering.
    % Avoid materializing a binomial number of paths on larger lattices.
    logCount = gammaln(edges+1)-gammaln(nl)-gammaln(nh);
    if logCount < log(4096)
        if nl == 1
            down = false(1,edges);
        else
            choices = nchoosek(1:edges,nl-1);
            count = size(choices,1);
            down = false(count,edges);
            down((1:count)'+(choices-1)*count) = true;
        end
        count = size(down,1);
        grid = [ones(count,1),1+cumsum(down,2)+nl*cumsum(~down,2)];
        paths = [grid,repmat(s.onVertices,count,1)];
        logWeight = zeros(count,1);
        for j = 1:count
            logWeight(j) = log_simplex_det(s.vertices(paths(j,:),:));
        end
        [logWeight,order] = sort(logWeight);
        weight = exp(logWeight-logWeight(end));
        logVolume = logWeight(end)+log(sum(weight))-gammaln(d+1);
        cdf = cumsum(weight); cdf = cdf/cdf(end);
        keep = diff([0;cdf]) > 0;
        s.edges = [0;cdf(keep)];
        s.paths = paths(order(keep),:);
    else
        % The product of the two simplices has equal-volume staircase cells.
        % Mapping back to the slice normalizes each vertex by 1/a + 1/b,
        % so relative cell weights are products of a*b/(a+b) along the path.
        a = E-e(below); b = (e(above)-E).';
        cellWeight = log(a) + log(b) - log(a+b);
        suffix = -inf(nl+1,nh+1);
        suffix(nl,nh) = cellWeight(nl,nh);
        s.downProbability = zeros(nl,nh);
        for r = nl:-1:1
            for c = nh:-1:1
                if r==nl && c==nh, continue; end
                down = suffix(r+1,c); right = suffix(r,c+1);
                peak = max(down,right);
                total = peak + log(exp(down-peak)+exp(right-peak));
                suffix(r,c) = cellWeight(r,c)+total;
                s.downProbability(r,c) = exp(down-total);
            end
        end
        path = [1:nl,2*nl:nl:nl*nh];
        logDet = log_simplex_det(s.vertices([path,s.onVertices],:));
        logVolume = logDet + suffix(1,1) - sum(cellWeight(path)) - gammaln(d+1);
    end
end

function logDet = log_simplex_det(vertices)
    [~,R] = qr((vertices(2:end,:)-vertices(1,:)).',0);
    logDet = sum(log(abs(diag(R))));
end

function X = sample_slice(s,n,seed)
% Choose a simplex in proportion to volume, then draw uniform barycentrics.
    stream = RandStream('mt19937ar','Seed',seed);
    if isfield(s,'paths')
        paths = s.paths(discretize(rand(stream,n,1),s.edges),:);
    else
        [nl,nh] = size(s.downProbability);
        paths = ones(n,nl+nh-1);
        for j = 2:size(paths,2)
            current = paths(:,j-1);
            down = rand(stream,n,1) < s.downProbability(current);
            paths(:,j) = current + down + nl*(~down);
        end
        paths = [paths,repmat(s.onVertices,n,1)];
    end
    bary = -log(rand(stream,size(paths)));
    bary = bary./sum(bary,2);
    X = zeros(n,size(s.vertices,2));
    for j = 1:size(paths,2)
        X = X + bary(:,j).*s.vertices(paths(:,j),:);
    end
end
