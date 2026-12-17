function [R,images]=sweep_methods(mu,S,A,mask)
% PSNR and SSIM of the ten compared methods on one sinogram S, over the
% whole image and inside the object (mask, see object_mask).
% Needs ModuleB/core on the path. A=system_matrix(S.N,S.theta,S.xp).
filters=["ram-lak","shepp-logan","cosine","hann"];
[lambda,iterations]=sirt_settings;
images=cell(10,1); names=strings(10,1);
for f=1:4
    X=reconstruct_fbp_custom(S.p/S.dx,S.theta,char(filters(f)),1,S.N);
    images{f}=X;          names(f)="FBP "+filters(f);
    images{4+f}=max(X,0); names(4+f)="FBP "+filters(f)+", negatives 0";
end
images{9}=reconstruct_sirt(S,iterations,lambda,A);                       names(9)="SIRT";
images{10}=reconstruct_sirt(S,iterations,lambda,A,'nonnegative',false);  names(10)="SIRT, negatives allowed";
V=zeros(10,4);
for m=1:10
    q=evaluate_pair(mu,images{m}); in=evaluate_inside(mu,images{m},mask);
    V(m,:)=[q.PSNR_dB q.SSIM in.PSNR_dB in.SSIM];
end
R=[table(names,'VariableNames',{'Method'}) ...
    array2table(V,'VariableNames',{'PSNR','SSIM','PSNR_inside','SSIM_inside'})];
end
