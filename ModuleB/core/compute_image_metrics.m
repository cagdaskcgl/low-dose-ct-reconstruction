function metrics = compute_image_metrics(recon, ref, signal_mask, bg_mask)
%COMPUTE_IMAGE_METRICS Computes image quality metrics between a reconstruction and reference.
    validateattributes(recon, {'numeric'}, {'2d', 'real', 'nonempty'}, mfilename, 'recon', 1);
    validateattributes(ref, {'numeric'}, {'2d', 'real', 'nonempty', 'size', size(recon)}, mfilename, 'ref', 2);

    recon = double(recon);
    ref = double(ref);

    if nargin < 3 || isempty(signal_mask) || nargin < 4 || isempty(bg_mask)
        x = linspace(-1, 1, size(ref, 2));
        y = linspace(-1, 1, size(ref, 1));
        [X, Y] = meshgrid(x, -y);

        if nargin < 3 || isempty(signal_mask)
            signal_mask = ((X - 0).^2 + (Y - 0.35).^2) <= 0.05^2;
        end
        if nargin < 4 || isempty(bg_mask)
            bg_mask = ((X - 0.45).^2 + (Y - 0).^2) <= 0.04^2;
        end
    end

    validateattributes(signal_mask, {'logical', 'numeric'}, {'2d', 'size', size(ref)}, mfilename, 'signal_mask', 3);
    validateattributes(bg_mask, {'logical', 'numeric'}, {'2d', 'size', size(ref)}, mfilename, 'bg_mask', 4);
    signal_mask = logical(signal_mask);
    bg_mask = logical(bg_mask);

    MSE = mean((ref(:) - recon(:)).^2);
    if MSE == 0
        PSNR = Inf;
    else
        PSNR = 10 * log10(1 / MSE);
    end
    SSIM = ssim(recon, ref, 'DynamicRange', 1);

    s_vals = recon(signal_mask);
    b_vals = recon(bg_mask);

    SignalMean = mean(s_vals);
    BgMean = mean(b_vals);
    SignalVar = var(s_vals, 0);
    BgVar = var(b_vals, 0);

    denom = sqrt(SignalVar + BgVar);
    if denom == 0
        if SignalMean == BgMean
            CNR = NaN;
        else
            CNR = Inf;
        end
    else
        CNR = abs(SignalMean - BgMean) / denom;
    end

    metrics = struct( ...
        'MSE', MSE, ...
        'PSNR', PSNR, ...
        'SSIM', SSIM, ...
        'CNR', CNR, ...
        'SignalMean', SignalMean, ...
        'BgMean', BgMean, ...
        'SignalVar', SignalVar, ...
        'BgVar', BgVar);
end
