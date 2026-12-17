function q=evaluate_inside(reference,reconstruction,mask,peak)
% PSNR and SSIM of a reconstruction inside the object only.
% mask comes from the reference (object_mask). Empty background around the
% object, where a non-negativity rule is right by construction, is left out.
%   PSNR  from the mean squared error over the mask pixels
%   SSIM  mean of the SSIM map over the mask pixels
% peak is the same full scale as in evaluate_pair: the largest reference
% value of the whole image. The SSIM window is a few pixels wide, so pixels
% at the rim still see a little of the background.
assert(islogical(mask) && isequal(size(mask),size(reference)) && any(mask(:)), ...
    'mask must be a nonempty logical image of the same size.');
assert(isequal(size(reference),size(reconstruction)),'Image sizes differ.');
if nargin<4 || isempty(peak), peak=max(reference(:)); end
assert(isscalar(peak) && isfinite(peak) && peak>0,'peak must be a positive number.');
q.MSE=mean((reference(mask)-reconstruction(mask)).^2);
q.PSNR_dB=10*log10(peak^2/q.MSE);                  % Inf when the MSE is 0
[~,map]=ssim(reconstruction,reference,'DynamicRange',peak);
q.SSIM=mean(map(mask));
q.Peak=peak; q.Fraction=nnz(mask)/numel(mask);
end
