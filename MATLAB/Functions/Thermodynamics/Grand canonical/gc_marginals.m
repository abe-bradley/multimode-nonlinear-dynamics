function [x,rho] = gc_marginals(k,x,U,P,epsilon)
    [~,~,~,J] = gc_intensives(U,P,epsilon);
    m = J(k,:).';
    if any(m==0)
        error('gc_marginals:SingularDistribution','The occupation is fixed at zero.')
    end

    x = x(x>=0);
    rho = exp(-x(:).'./m)./m;
    if isscalar(m), rho = reshape(rho,size(x)); end
end
