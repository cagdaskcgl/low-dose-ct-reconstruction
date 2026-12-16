function q = evaluate_pair(reference, reconstruction, signalMask, backgroundMask, peak)
% MSE, PSNR, SSIM and CNR of one reconstruction against its reference.
% Both images must use the same unit, for example [0,1] or mm^-1.
% peak is the image value that counts as full scale in PSNR and SSIM.
% Default: the largest reference value, so the unit does not affect them.
% MSE keeps the squared image unit. Masks may be [] when CNR is not needed.
validateattributes(reference, {'double'}, {'2d','real','finite','nonempty'});
validateattributes(reconstruction, {'double'}, {'2d','real','finite','nonempty'});
assert(isequal(size(reference),size(reconstruction)), 'Image sizes differ.');
q.MSE = mean((reference(:)-reconstruction(:)).^2);
if nargin < 5 || isempty(peak), peak = max(reference(:)); end
assert(isscalar(peak) && isfinite(peak) && peak>0, 'peak must be a positive number.');
q.Peak = peak;
if q.MSE == 0, q.PSNR_dB = Inf;
else, q.PSNR_dB = 10*log10(peak^2/q.MSE); end
q.SSIM = ssim(reconstruction,reference,'DynamicRange',peak);
q.CNR = NaN; q.CNRStatus = "ROIs not supplied";
if nargin < 4 || isempty(signalMask) || isempty(backgroundMask), return; end
assert(islogical(signalMask) && islogical(backgroundMask), 'Masks must be logical.');
assert(isequal(size(signalMask),size(reference)) && ...
    isequal(size(backgroundMask),size(reference)), 'ROI sizes differ.');
assert(nnz(signalMask)>=2 && nnz(backgroundMask)>=2, 'Each ROI needs two pixels.');
assert(~any(signalMask(:) & backgroundMask(:)), 'ROIs overlap.');
s = reconstruction(signalMask); b = reconstruction(backgroundMask);
denominator = sqrt(var(s,0)+var(b,0));
if denominator < 1e-9*peak   % only rounding error is left, CNR has no meaning
    q.CNRStatus = "Undefined zero ROI variance";
else
    q.CNR = abs(mean(s)-mean(b))/denominator;
    q.CNRStatus = "Defined";
end
end
