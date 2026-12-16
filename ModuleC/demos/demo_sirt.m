function T=demo_sirt
% First SIRT images: noiseless Module A phantom, 45 views, lambda = 1.
root=fileparts(fileparts(mfilename('fullpath')));
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'..','ModuleA'),fullfile(root,'..','ModuleB','core'));
[full180,mu]=gateA(257); S=forwardA(mu,full180.dx,45,Inf,495);
keep=[1 10 50 200];
t=tic; [~,info]=reconstruct_sirt(S,max(keep),1,[],'keep',keep); seconds=toc(t);
images=reshape(info.images,S.N,S.N,[]); names="SIRT "+keep+" iterations";
names=replace(names,"SIRT 1 iterations","SIRT 1 iteration");
% Same solver without the non-negativity rule, and FBP with it, to separate
% the effect of the rule from the effect of iterating.
[free,infoFree]=reconstruct_sirt(S,max(keep),1,[],'nonnegative',false);
ramlak=reconstruct_fbp_custom(S.p/S.dx,S.theta,'ram-lak',1,S.N);
hann=reconstruct_fbp_custom(S.p/S.dx,S.theta,'hann',1,S.N);
images=cat(3,images,free,ramlak,hann,max(ramlak,0),max(hann,0));
names=[names,"SIRT 200, negatives allowed","FBP Ram-Lak","FBP Hann", ...
    "FBP Ram-Lak, negatives set to 0","FBP Hann, negatives set to 0"];
fig=figure('Visible','off','Color','w','Position',[50 50 1500 780]);
try, theme(fig,'light'); catch, end
t=tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');
nexttile(t); imshow(mu,[0 0.02]); title('Reference');
n=numel(names); residual=[info.residual(keep);infoFree.residual(end);NaN(4,1)]; psnr=zeros(n,1); ssimv=psnr;
for k=1:n
    q=evaluate_pair(mu,images(:,:,k)); psnr(k)=q.PSNR_dB; ssimv(k)=q.SSIM;
    if k>7, continue; end                     % the last two are in the table only
    nexttile(t); imshow(images(:,:,k),[0 0.02]);
    title({names(k),sprintf('PSNR %.1f dB   SSIM %.2f',q.PSNR_dB,q.SSIM)});
end
title(t,'45 views, no noise (student project, not for diagnosis)');
T=table(names',residual,psnr,ssimv,'VariableNames',{'Method','RelativeResidual','PSNR_dB','SSIM'});
disp(T); fprintf('SIRT with matrix building: %.1f s\n',seconds);
exportgraphics(fig,fullfile(root,'results','figures','sirt_first_images.png'),'Resolution',130); close(fig);
writetable(T,fullfile(root,'results','tables','sirt_first_images.csv'));
end
