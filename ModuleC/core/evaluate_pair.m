function q = evaluate_pair(reference, reconstruction, signalMask, backgroundMask)
validateattributes(reference, {'double'}, {'2d','real','finite','nonempty'});
validateattributes(reconstruction, {'double'}, {'2d','real','finite','nonempty'});
assert(isequal(size(reference),size(reconstruction)), 'Image sizes differ.');
q.MSE = mean((reference(:)-reconstruction(:)).^2);
if q.MSE == 0, q.PSNR_dB = Inf;
else, q.PSNR_dB = 10*log10(1/q.MSE); end
q.SSIM = ssim(reconstruction,reference,'DynamicRange',1);
q.CNR = NaN; q.CNRStatus = "ROIs not supplied";
if nargin < 4 || isempty(signalMask) || isempty(backgroundMask), return; end
assert(islogical(signalMask) && islogical(backgroundMask), 'Masks must be logical.');
assert(isequal(size(signalMask),size(reference)) && ...
    isequal(size(backgroundMask),size(reference)), 'ROI sizes differ.');
assert(nnz(signalMask)>=2 && nnz(backgroundMask)>=2, 'Each ROI needs two pixels.');
assert(~any(signalMask(:) & backgroundMask(:)), 'ROIs overlap.');
s = reconstruction(signalMask); b = reconstruction(backgroundMask);
denominator = sqrt(var(s,0)+var(b,0));
if denominator == 0
    q.CNRStatus = "Undefined zero ROI variance";
else
    q.CNR = abs(mean(s)-mean(b))/denominator;
    q.CNRStatus = "Defined";
end
end
