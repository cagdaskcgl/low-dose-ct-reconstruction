function [sino_noisy, sino_clean, info] = simulate_lowdose_sinogram(img, num_angles, photon_count, mu_scale, seed)
%SIMULATE_LOWDOSE_SINOGRAM Generates clean and Poisson-noisy CT sinograms.
    if nargin < 1
        img = [];
    end
    if nargin < 2 || isempty(num_angles)
        num_angles = 180;
    end
    if nargin < 3 || isempty(photon_count)
        photon_count = 1e5;
    end
    if nargin < 4 || isempty(mu_scale)
        mu_scale = 0.02;
    end
    if nargin < 5
        seed = [];
    end

    if ~isempty(img)
        validateattributes(img, {'numeric'}, {'2d', 'real', 'nonempty'}, mfilename, 'img', 1);
    end
    validateattributes(num_angles, {'numeric'}, {'scalar', 'integer', 'positive'}, mfilename, 'num_angles', 2);
    validateattributes(photon_count, {'numeric'}, {'scalar', 'real', 'positive'}, mfilename, 'photon_count', 3);
    validateattributes(mu_scale, {'numeric'}, {'scalar', 'real', 'positive', 'finite'}, mfilename, 'mu_scale', 4);
    if ~isempty(seed)
        validateattributes(seed, {'numeric'}, {'scalar', 'real', 'nonnegative', 'finite'}, mfilename, 'seed', 5);
        rng(seed);
    end

    [sino_clean, theta, xp] = forward_project(img, num_angles);
    sino_clean = double(sino_clean);
    photon_count = double(photon_count);
    mu_scale = double(mu_scale);

    transmission = exp(-mu_scale * sino_clean);
    mean_transmission = mean(transmission(:));

    if isinf(photon_count)
        sino_noisy = sino_clean;
        sinogram_snr_db = Inf;
    else
        lambda = photon_count * transmission;
        if exist('poissrnd', 'file') == 2
            counts = poissrnd(lambda);
        else
            counts = sample_poisson(lambda);
        end

        counts = max(counts, 1);
        sino_noisy = -log(counts / photon_count) / mu_scale;

        noise = sino_noisy - sino_clean;
        sig_power = sum(sino_clean(:).^2);
        noise_power = sum(noise(:).^2);
        if noise_power > 0
            sinogram_snr_db = 10 * log10(sig_power / noise_power);
        else
            sinogram_snr_db = Inf;
        end
    end

    info = struct( ...
        'theta', theta, ...
        'xp', xp, ...
        'photon_count', photon_count, ...
        'mu_scale', mu_scale, ...
        'mean_transmission', mean_transmission, ...
        'sinogram_snr_db', sinogram_snr_db);
end
