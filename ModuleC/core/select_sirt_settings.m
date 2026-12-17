function [choice,losses]=select_sirt_settings(T)
% Choose one lambda and one iteration count from the phantom study table.
% The rule was written before the study was run:
%   1. Use the noisy phantom conditions only (Module A radon sinograms).
%   2. In each condition, loss = best mean PSNR of any setting minus the
%      mean PSNR of this setting.
%   3. Average the loss over the conditions, each with equal weight.
%   4. Among settings within 0.05 dB of the smallest average loss, take the
%      fewest iterations; if tied, the smaller lambda.
% CT slices and the exact-sinogram runs play no part in the choice.
tolerance=0.05;
T=T(T.Source=="radon" & isfinite(T.I0),:);
[~,~,condition]=unique(T(:,{'Views','I0'}),'rows');
best=accumarray(condition,T.PSNR_mean,[],@max);
bestSSIM=accumarray(condition,T.SSIM_mean,[],@max);
T.PSNR_loss=best(condition)-T.PSNR_mean;
T.SSIM_loss=bestSSIM(condition)-T.SSIM_mean;
losses=groupsummary(T,{'Lambda','Iteration'},{'mean','max'},{'PSNR_loss','SSIM_loss'});
assert(all(losses.GroupCount==max(condition)),'A setting is missing in some condition.');
near=losses(losses.mean_PSNR_loss<=min(losses.mean_PSNR_loss)+tolerance,:);
near=sortrows(near,{'Iteration','Lambda'});
choice=near(1,:);
end
