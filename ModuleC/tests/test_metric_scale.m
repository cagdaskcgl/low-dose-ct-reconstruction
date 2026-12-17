function test_metric_scale
% The unit of the images must not change PSNR, SSIM or CNR (requirement C2).
P=max(phantom('Modified Shepp-Logan',256),0);
theta=0:3:177;
X=iradon(radon(P,theta),theta,'linear','Hann',1,256);
[s,b]=phantom_rois(256);
q=evaluate_pair(P,X,s,b);
for scale=[0.02 1000]          % 0.02 gives mm^-1 in the Module A convention
    r=evaluate_pair(scale*P,scale*X,s,b);
    assert(abs(r.PSNR_dB-q.PSNR_dB)<1e-9,'PSNR depends on the unit');
    assert(abs(r.SSIM-q.SSIM)<1e-9,'SSIM depends on the unit');
    assert(abs(r.CNR-q.CNR)<1e-9*q.CNR,'CNR depends on the unit');
    assert(abs(r.MSE-scale^2*q.MSE)<1e-9*r.MSE,'MSE must scale with the square');
end

% The earlier behaviour (peak fixed at 1) must be visibly wrong in mm^-1.
old=evaluate_pair(0.02*P,0.02*X,[],[],1);
assert(old.PSNR_dB-q.PSNR_dB>30);

% SSIM of two constant images has the closed form (2ab+c)/(a^2+b^2+c).
a=0.8; d=0.4; L=2; c=(0.01*L)^2;
r=evaluate_pair(a*ones(32),d*ones(32),[],[],L);
assert(abs(r.SSIM-(2*a*d+c)/(a^2+d^2+c))<1e-10);

% An unusable peak is rejected.
failed=false;
try
    evaluate_pair(zeros(8),ones(8));
catch
    failed=true;
end
assert(failed,'Zero peak accepted');
fprintf('Metric scale checks passed.\n');
end
