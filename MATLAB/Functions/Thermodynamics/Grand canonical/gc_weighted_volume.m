function [dW,sign_dW,log_dW] = gc_weighted_volume(U,P,epsilon,alpha,dO)
    if nargin<5 || isempty(dO), dO = [0 0]; end
    [T,mu,S,J] = gc_intensives(U,P,epsilon);

    %% Weighted volume
    log_dW = S;
    if nargin>=4 && any(alpha)
        a = alpha(:)+1;
        L = length(epsilon)+sum(gammaln(a)+a.*log(J),1);
        log_dW = reshape(L,size(T));
    end
    sign_dW = double(isfinite(log_dW));

    %% Derivatives at fixed lambda1 = 1/T and lambda2 = -mu/T
    if any(dO) && any(T==0 | isnan(T),'all')
        error('gc_weighted_volume:UndefinedBath','Derivatives require finite, unique multipliers.')
    end
    if dO(1)>0
        log_dW = log_dW-dO(1)*log(abs(T));
        sign_dW = sign_dW.*sign(1./T).^dO(1);
    end
    if dO(2)>0
        log_lambda2 = log(abs(mu))-log(abs(T));
        uniform = isinf(T);
        log_lambda2(uniform) = -log(J(1,uniform(:)));  % lambda2 = M/P
        log_dW = log_dW+dO(2)*log_lambda2;
        sign_dW = sign_dW.*(-sign(mu).*sign(T)).^dO(2);
    end
    dW = sign_dW.*exp(log_dW);
end
