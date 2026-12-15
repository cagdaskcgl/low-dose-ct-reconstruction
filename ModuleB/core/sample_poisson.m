function k = sample_poisson(lambda)
%SAMPLE_POISSON Vectorized Poisson sampler without Statistics Toolbox.
    k = zeros(size(lambda));
    small_mask = (lambda > 0) & (lambda < 30);
    large_mask = (lambda >= 30);

    if any(small_mask(:))
        lam_s = lambda(small_mask);
        L = exp(-lam_s);
        k_s = zeros(size(lam_s));
        p = ones(size(lam_s));
        active = true(size(lam_s));

        while any(active)
            k_s(active) = k_s(active) + 1;
            p(active) = p(active) .* rand(nnz(active), 1);
            active = p > L;
        end
        k(small_mask) = k_s - 1;
    end

    if any(large_mask(:))
        lam_l = lambda(large_mask);
        k(large_mask) = max(0, round(lam_l + sqrt(lam_l) .* randn(size(lam_l))));
    end
end
