function MM = gc_moments(U,P,epsilon,alpha)
    [T,~,~,J] = gc_intensives(U,P,epsilon);

    alpha = alpha(:);
    k = alpha~=0;
    if ~any(k)
        MM = ones(size(T));
    elseif sum(alpha)==1
        MM = reshape(J(k,:),size(T));
    else
        % <prod J_k^alpha_k> = prod alpha_k! <J_k>^alpha_k
        a = alpha(k);
        L = gammaln(a+1)+a.*log(J(k,:));
        MM = reshape(exp(sum(L,1)),size(T));
    end
end
