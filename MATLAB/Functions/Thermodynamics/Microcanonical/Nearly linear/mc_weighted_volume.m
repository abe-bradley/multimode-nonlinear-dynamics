function [dW,sign_dW,log_dW] = mc_weighted_volume(U,P,epsilon,alpha,dO)
%MC_WEIGHTED_VOLUME Monomial-weighted microcanonical volume and derivatives.
%   [DW,SIGN_DW,LOG_DW] = MC_WEIGHTED_VOLUME(U,P,EPSILON,ALPHA,DO) evaluates
%
%     d_U^DO(1) d_P^DO(2) integral prod(J.^ALPHA)
%         * delta(U-EPSILON*J) * delta(P-sum(J)) dJ.
%
%   ALPHA contains one nonnegative integer per mode. Empty or omitted ALPHA
%   selects the ordinary volume. Empty or omitted DO selects [0 0]. U and P
%   may be scalars or equal-sized arrays, with either scalar expanded.
%   Derivatives hold EPSILON and ALPHA fixed, in the input U/P coordinates.
%   At the outer edges use the inward limit. At interior knots use the
%   limit from the left up to the mean energy, and the right above it.
%   Derivatives are piecewise ordinary derivatives, without delta terms.
%
%   SIGN_DW and LOG_DW give the sign and log magnitude even if DW itself
%   underflows or overflows. The volume uses nonnegative terms. Only a
%   poorly resolved derivative requires the Symbolic Math Toolbox.

    validateattributes(epsilon,{'numeric'},{'real','finite','vector','nonempty'}, ...
        mfilename,'epsilon');
    epsilon = double(epsilon(:).');
    if nargin < 4 || isempty(alpha)
        alpha = zeros(size(epsilon));
    end
    if nargin < 5 || isempty(dO)
        dO = [0 0];
    end
    validateattributes(alpha,{'numeric'}, ...
        {'real','finite','vector','nonnegative','integer','numel',numel(epsilon)}, ...
        mfilename,'alpha');
    validateattributes(dO,{'numeric'}, ...
        {'real','finite','vector','nonnegative','integer','numel',2}, ...
        mfilename,'dO');
    validateattributes(U,{'numeric'},{'real'},mfilename,'U');
    validateattributes(P,{'numeric'},{'real'},mfilename,'P');
    alpha = double(alpha(:).');
    dO = double(dO(:).');
    if ~isscalar(U) && ~isscalar(P) && ~isequal(size(U),size(P))
        error('mc_weighted_volume:InputSize', ...
            'U and P must be scalars or arrays of equal size.')
    end
    [U,P,output_size] = expand_inputs(double(U),double(P));

    [sign_dW,log_dW] = cached_integral(U,P,epsilon,alpha,dO);
    log_dW = log_dW + sum(gammaln(alpha + 1));
    dW = zeros(output_size);
    nonzero = sign_dW ~= 0;
    dW(nonzero) = sign_dW(nonzero).*exp(log_dW(nonzero));
end

function [sign_value,log_value] = cached_integral(U,P,epsilon,alpha,dO)
% Cache Phi_g, without prod(alpha!), in the original input coordinates.
    persistent context keys signs logs f groups g_base
    if isempty(context) || ~isequaln(context.U,U) ...
            || ~isequaln(context.P,P) || ~isequaln(context.epsilon,epsilon)
        context = struct('U',U,'P',P,'epsilon',epsilon);
        [D,f,groups] = degeneracy(epsilon);
        [~,order] = sort(epsilon(f));
        f = f(order);
        g_base = D(f);
        keys = zeros(0,numel(f) + 2);
        signs = {};
        logs = {};
    end

    g = g_base;
    if any(alpha)
        for k = 1:numel(f)
            g(k) = g(k) + sum(alpha(groups{f(k)}));
        end
    end
    key = [g,dO];
    hit = find(all(keys == key,2),1);
    if isempty(hit)
        tau = repelem(epsilon(f),g);
        [sign_value,log_value] = evaluate_integral(U,P,tau,dO,mean(epsilon));
    else
        sign_value = signs{hit};
        log_value = logs{hit};
        keys(hit,:) = [];
        signs(hit) = [];
        logs(hit) = [];
    end
    keys(end+1,:) = key;
    signs{end+1} = sign_value;
    logs{end+1} = log_value;
    if size(keys,1) > 128
        keys(1,:) = [];
        signs(1) = [];
        logs(1) = [];
    end
end

function [sg,lg] = evaluate_integral(U,P,tau,dO,center)
% Each copy of tau contributes one linear factor to the Laplace transform.
% Strip P^degree/degree! from the table and restore it in the log domain.
    sg = zeros(size(U));
    lg = -Inf(size(U));
    n = numel(tau);
    degree = n - 2 - sum(dO);
    lo = tau(1).*P;
    hi = tau(end).*P;
    tol = 32*eps((tau(end)-tau(1)).*P);
    low = U<lo & U>=lo-tol;
    high = U>hi & U<=hi+tol;
    U(low) = lo(low);
    U(high) = hi(high);
    valid = isfinite(U) & isfinite(P) & P>0 & U>=lo & U<=hi;
    if ~any(valid,'all'), return; end
    if tau(1)==tau(end)
        error('mc_weighted_volume:SingularSpectrum', ...
            'A constant spectrum has no ordinary density in energy.')
    end
    if degree<0, return; end
    logfact = gammaln(degree+1);

    % Budget O(n*eps) accumulated roundoff against a 1e-10 relative target.
    guard = min(1e-2,n*eps/1e-10);
    if sum(dO)<=1 && numel(U)>max(64,n) && n>=3 && n<=512
        ix = find(valid & U>lo & U<hi);
        B = batch_table(tau,U(ix),P(ix),dO,guard);
        % Knots, tiny values and ill-conditioned derivatives use scaled rows.
        good = abs(B)>1e-100 & isfinite(B);
        idx = ix(good);
        sg(idx) = sign(B(good));
        lg(idx) = log(abs(B(good))) + degree*log(P(idx)) - logfact;
        valid(idx) = false;
    end

    for k = find(valid(:)).'
        q = (U(k)-P(k)*tau)/P(k);
        % The pair b,b+1 brackets U/P. A consistent one-sided test also
        % excludes zero-width pairs at knots, including repeated endpoints.
        if U(k)==lo(k) || (U(k)>center*P(k) && U(k)~=hi(k))
            b = sum(q>=0);
        else
            b = sum(q>0);
        end
        if b==0 || b==n, continue; end
        [value,scale,uncertain] = scaled_table(tau,q,b,dO,guard);
        if uncertain
            [sg(k),lg(k)] = exact_entry(tau,U(k),P(k),b,dO,q==0);
        elseif value~=0
            sg(k) = sign(value);
            lg(k) = log(abs(value)) + scale;
        end
        lg(k) = lg(k) + degree*log(P(k)) - logfact;
    end
end

function [value,scale,uncertain] = scaled_table(t,q,b,dO,guard)
% Only intervals containing both b and b+1 contribute. Updating from the
% left preserves the second parent until its last use.
    n = numel(t);
    last_volume = n - sum(dO);
    v = zeros(1,n);
    v(b) = 1/(t(b+1)-t(b));
    scale = 0;
    uncertain = false;
    for m = 3:n
        first = max(1,b-m+2);
        last = min(b,n-m+1);
        peak = 0;
        if m<=last_volume
            for i = first:last
                j = i+m-1;
                v(i) = (q(i)*v(i)-q(j)*v(i+1))/(t(j)-t(i));
                peak = max(peak,v(i));
            end
        else
            % Each derivative replaces one final row. Bound cancellation
            % through all derivative rows by propagating absolute terms.
            if m==last_volume+1, bound = v; end
            for i = first:last
                j = i+m-1;
                if m<=n-dO(2)
                    z = v(i)-v(i+1);
                    mag = bound(i)+bound(i+1);
                else
                    z = t(j)*v(i+1)-t(i)*v(i);
                    mag = abs(t(j))*bound(i+1)+abs(t(i))*bound(i);
                end
                v(i) = z/(t(j)-t(i));
                bound(i) = mag/(t(j)-t(i));
                peak = max(peak,bound(i));
            end
        end
        if peak==0, break; end
        if peak<1e-100 || peak>1e100
            v(first:last) = v(first:last)/peak;
            if m>last_volume
                bound(first:last) = bound(first:last)/peak;
            end
            scale = scale + log(peak);
        end
    end
    value = v(1);
    if last_volume<n && peak~=0
        uncertain = abs(value)<guard*bound(1) || ~isfinite(value);
    end
end

function B = batch_table(t,U,P,dO,guard)
% Traverse the same recurrence with the low endpoint decreasing and the
% high endpoint increasing. Storage for one state is a single row v.
    n = numel(t);
    gaps = t(:)-t;
    gaps(gaps==0) = Inf;
    inverse = 1./gaps;
    B = zeros(size(U));
    q = zeros(1,n);
    v = zeros(1,n);
    for k = 1:numel(U)
        b = 0;
        for i = 1:n
            q(i) = (U(k)-P(k)*t(i))/P(k);
            b = b+(q(i)>0);
        end
        if b==0 || b==n || q(b+1)==0, continue; end
        % Stop one update early: v(n-1) and v(n) are the two parents.
        v(b+1) = inverse(b+1,b);
        for j = b+2:n-(b==1)
            v(j) = q(b)*v(j-1)*inverse(j,b);
        end
        for i = b-1:-1:1
            left = 0;
            for j = b+1:n-(i==1)
                left = (q(i)*left-q(j)*v(j))*inverse(j,i);
                v(j) = left;
            end
        end
        if b==1, v(n) = 0; end
        if b==n-1, v(n-1) = 0; end
        if dO(1)
            a = v(n-1);
            c = v(n);
        elseif dO(2)
            a = t(n)*v(n);
            c = t(1)*v(n-1);
        else
            B(k) = (q(1)*v(n-1)-q(n)*v(n))*inverse(n,1);
            continue
        end
        if abs(a-c)>=guard*(abs(a)+abs(c))
            B(k) = (a-c)*inverse(n,1);
        end
    end
end

function [sg,lg] = exact_entry(t,U,P,b,dO,at_knot)
% Re-evaluate only the unresolved derivative, using the exact binary inputs
% as rationals. Keep the same interval and any snapped boundary zeros.
    n = numel(t);
    sg = 0;
    lg = -Inf;
    if U==0 && dO(2)==0 && mod(dO(1),2)==1 && ...
            n-2-dO(1)>=nnz(at_knot) && isequal(t,-fliplr(t))
        return % Odd derivative at a smooth symmetry point.
    end
    if exist('sym','file')~=2
        error('mc_weighted_volume:VariablePrecisionUnavailable', ...
            'Resolving derivative cancellation requires the Symbolic Math Toolbox.')
    end
    t = sym(t,'f');
    q = sym(U,'f')/sym(P,'f') - t;
    q(at_knot) = 0;
    v = sym(zeros(1,n));
    v(b) = 1/(t(b+1)-t(b));
    for m = 3:n
        i = max(1,b-m+2):min(b,n-m+1);
        j = i+m-1;
        if m<=n-sum(dO)
            z = q(i).*v(i)-q(j).*v(i+1);
        elseif m<=n-dO(2)
            z = v(i)-v(i+1);
        else
            z = t(j).*v(i+1)-t(i).*v(i);
        end
        v(i) = z./(t(j)-t(i));
    end
    sg = double(sign(v(1)));
    if sg~=0
        lg = double(vpa(log(abs(v(1))),32));
    end
end

function [U_grid,P_grid,output_size] = expand_inputs(U,P)
    if isscalar(U)
        output_size = size(P);
        U_grid = repmat(U,output_size);
    else
        output_size = size(U);
        U_grid = U;
    end

    if isscalar(P)
        P_grid = repmat(P,output_size);
    else
        P_grid = P;
    end
end
