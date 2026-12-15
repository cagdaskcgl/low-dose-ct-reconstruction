function recon = reconstruct_fbp_library(sinogram, theta, filter_name, cutoff, output_size)
%RECONSTRUCT_FBP_LIBRARY Reconstructs a 2D CT image using MATLAB library FBP (iradon).
    if nargin < 3 || isempty(filter_name)
        filter_name = 'Ram-Lak';
    end
    if nargin < 4 || isempty(cutoff)
        cutoff = 1.0;
    end
    if nargin < 5
        output_size = [];
    end

    validateattributes(sinogram, {'numeric'}, {'2d', 'real', 'nonempty'}, mfilename, 'sinogram', 1);
    validateattributes(theta, {'numeric'}, {'vector', 'real', 'nonempty', 'numel', size(sinogram, 2)}, mfilename, 'theta', 2);
    validateattributes(cutoff, {'numeric'}, {'scalar', 'real', 'positive', '<=', 1}, mfilename, 'cutoff', 4);
    if ~isempty(output_size)
        validateattributes(output_size, {'numeric'}, {'scalar', 'integer', 'positive'}, mfilename, 'output_size', 5);
    end

    switch lower(string(filter_name))
        case "none"
            iradon_filter = 'none';
        case "ram-lak"
            iradon_filter = 'Ram-Lak';
        case "shepp-logan"
            iradon_filter = 'Shepp-Logan';
        case "cosine"
            iradon_filter = 'Cosine';
        case "hann"
            iradon_filter = 'Hann';
        otherwise
            error('reconstruct_fbp_library:UnsupportedFilter', ...
                'Unsupported filter_name ''%s''. Expected ''none'', ''Ram-Lak'', ''Shepp-Logan'', ''Cosine'', or ''Hann''.', ...
                char(filter_name));
    end

    sinogram = double(sinogram);
    theta = double(theta);
    cutoff = double(cutoff);

    if isempty(output_size)
        recon = iradon(sinogram, theta, 'linear', iradon_filter, cutoff);
    else
        recon = iradon(sinogram, theta, 'linear', iradon_filter, cutoff, double(output_size));
    end

    recon = double(recon);
end
