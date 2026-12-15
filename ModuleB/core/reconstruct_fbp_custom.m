function [recon, filt_sino] = reconstruct_fbp_custom(sinogram, theta, filter_name, cutoff, output_size)
%RECONSTRUCT_FBP_CUSTOM Reconstructs a 2D image using custom FFT-filtered backprojection.
%
% Each projection is filtered with the team's from-scratch filter, then
% backprojected with iradon(...,'none'), which retains the standard
% pi / (2*numel(theta)) scaling.

    if nargin < 3 || isempty(filter_name)
        filter_name = 'ram-lak';
    end
    if nargin < 4 || isempty(cutoff)
        cutoff = 1.0;
    end
    if nargin < 5
        output_size = [];
    end

    validateattributes(sinogram, {'numeric'}, {'2d', 'real', 'finite', 'nonempty'}, ...
        mfilename, 'sinogram', 1);
    validateattributes(theta, {'numeric'}, {'vector', 'real', 'finite', 'nonempty'}, ...
        mfilename, 'theta', 2);

    sinogram = double(sinogram);
    theta = double(theta(:)');

    [num_det, num_angles] = size(sinogram);
    if numel(theta) ~= num_angles
        error('reconstruct_fbp_custom:AngleMismatch', ...
            'Length of theta (%d) must match number of sinogram columns (%d).', ...
            numel(theta), num_angles);
    end

    if ~isempty(output_size)
        validateattributes(output_size, {'numeric'}, ...
            {'scalar', 'integer', 'positive', 'finite', 'real'}, ...
            mfilename, 'output_size', 5);
        output_size = double(output_size);
    end

    N_fft = max(64, 2^nextpow2(2 * num_det));
    [H, ~] = design_custom_filter(N_fft, filter_name, cutoff);

    sino_padded = zeros(N_fft, num_angles);
    sino_padded(1:num_det, :) = sinogram;

    sino_fft = fft(sino_padded, N_fft, 1);
    filt_padded = real(ifft(sino_fft .* H, N_fft, 1));
    filt_sino = filt_padded(1:num_det, :);

    if isempty(output_size)
        recon = iradon(filt_sino, theta, 'linear', 'none');
    else
        recon = iradon(filt_sino, theta, 'linear', 'none', 1.0, output_size);
    end
end
