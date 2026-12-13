function rho = gc_correlations(U,P,epsilon)
    u = U./P;
    rho = repmat(eye(length(epsilon)),1,1,numel(u));

    % At either edge, unoccupied modes have zero variance.
    for s = [1 -1]
        edge = min(s*epsilon);
        ii = s*u<=edge | s*U==edge.*P;
        k = s*epsilon~=edge;
        rho(k,:,ii(:)) = NaN;
        rho(:,k,ii(:)) = NaN;
    end
end
