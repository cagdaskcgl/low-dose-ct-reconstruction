function T=demo_metrics
% Four different defects tuned to the same PSNR. Shows why one metric is
% not enough. Writes results/figures/metrics_same_psnr.png and a table.
root=fileparts(fileparts(mfilename('fullpath')));
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'));
N=256; target=25; mse=10^(-target/10);
P=max(phantom('Modified Shepp-Logan',N),0);
[s,b]=phantom_rois(N);
old=rng(495,'twister'); rngGuard=onCleanup(@() rng(old)); %#ok<NASGU>

offset=P+sqrt(mse);
n=randn(N); noise=P+n*sqrt(mse/mean(n(:).^2));
blurOf=@(sigma) imgaussfilt(P,sigma,'FilterSize',41);
sigma=fzero(@(x) mean((blurOf(x)-P).^2,'all')-mse,[0.3 5]);
blur=blurOf(sigma);
% Streaks: difference between a 30-view and a 720-view reconstruction.
fbp=@(V) iradon(radon(P,(0:V-1)*180/V),(0:V-1)*180/V,'linear','Ram-Lak',1,N);
d=fbp(30)-fbp(720); streak=P+d*sqrt(mse/mean(d(:).^2));

names=["Constant offset","Blur","Noise","Streaks"]; images={offset,blur,noise,streak};
fig=figure('Visible','off','Color','w','Position',[50 50 1500 400]);
try, theme(fig,'light'); catch, end
t=tiledlayout(fig,1,5,'TileSpacing','compact','Padding','compact');
nexttile(t); imshow(P,[0 1]); title('Reference');
hold on; contour(s,[0.5 0.5],'r','LineWidth',1.2); contour(b,[0.5 0.5],'c','LineWidth',1.2);
rows=cell(4,4);
for k=1:4
    q=evaluate_pair(P,images{k},s,b);
    rows(k,:)={names(k),q.PSNR_dB,q.SSIM,q.CNR};
    if isnan(q.CNR), cnr="no variation"; else, cnr=sprintf('%.1f',q.CNR); end
    nexttile(t); imshow(images{k},[0 1]);
    title({names(k),sprintf('PSNR %.1f dB',q.PSNR_dB),sprintf('SSIM %.2f   CNR %s',q.SSIM,cnr)});
end
title(t,'Same PSNR, different defects (student project, not for diagnosis)');
T=cell2table(rows,'VariableNames',{'Defect','PSNR_dB','SSIM','CNR'});
exportgraphics(fig,fullfile(root,'results','figures','metrics_same_psnr.png'),'Resolution',150);
close(fig);
writetable(T,fullfile(root,'results','tables','metrics_same_psnr.csv'));
disp(T);
end
