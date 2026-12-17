function results = demo_week6_visible
% Visible walk-through of the Week 6 evaluation. Outputs go to results/runs.
root=fileparts(fileparts(mfilename('fullpath')));
oldPath=path; pathGuard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'tests'),fullfile(root,'week6'));
outputDir=fullfile(root,'results','runs',['verified_visible_' datestr(now,'yyyymmdd_HHMMSS')]);
mkdir(outputDir);
diary(fullfile(outputDir,'validation_log.txt'));
fprintf('EEE495 Week 6 visible validation\n%s\nMATLAB %s\n',datestr(now,30),version);
test_evaluate_pair;
P=double(phantom('Modified Shepp-Logan',256));
[signalMask,backgroundMask]=phantom_rois(256);
assert((max(P(signalMask))-min(P(signalMask)))<1e-10 && (max(P(backgroundMask))-min(P(backgroundMask)))<1e-10, ...
    'ROIs must be homogeneous on the reference.');
assert(abs(mean(P(signalMask))-mean(P(backgroundMask)))>0.05,'ROI contrast too small.');
fprintf('Fixed phantom ROIs: signal centre (0,0.35), radius 0.05; background centre (0.45,0), radius 0.04.\n');
fprintf('Reference means: signal %.6f, background %.6f; pixels %d, %d.\n', ...
    mean(P(signalMask)),mean(P(backgroundMask)),nnz(signalMask),nnz(backgroundMask));
roiFile=fullfile(outputDir,'roi_masks.mat');
save(roiFile,'signalMask','backgroundMask','P');
diary off;
results=run_week6_integration(fullfile(outputDir,'experiment'),roiFile);
diary(fullfile(outputDir,'validation_log.txt'));
assert(height(results)==24,'Expected 24 evaluation rows.');
assert(all(isfinite(results.MSE)) && all(isfinite(results.PSNR_dB)) && all(isfinite(results.SSIM)));
assert(all(results.CNRStatus=="Defined"),'Unexpected CNR status.');
fprintf('PASS: 24 rows, finite MSE/PSNR/SSIM, all CNR ROIs defined.\n');
views=[18 45 90 180];
f1=figure('Name','EEE495 Step 1 Phantom and sinograms','Color','w','Position',[40 60 1400 780]);
t=tiledlayout(f1,2,3,'TileSpacing','compact');
nexttile;imshow(P,[0 1]);title('Reference phantom 256 x 256');hold on;
contour(signalMask,[0.5 0.5],'r','LineWidth',1.5);contour(backgroundMask,[0.5 0.5],'c','LineWidth',1.5);
for M=views
    a=load(fullfile(outputDir,'experiment',sprintf('moduleA_%03d.mat',M)));
    nexttile;imagesc(a.theta,a.xp,a.sinogram_data);axis xy;colormap gray;
    xlabel('Angle (degrees)');ylabel('Detector (pixels)');title(sprintf('%d projections',M));
end
sgtitle('Module A: the same object measured at different angle counts');
exportgraphics(f1,fullfile(outputDir,'visible_sinograms.png'),'Resolution',180);drawnow;
f2=figure('Name','EEE495 Step 2 Sparse view reconstruction','Color','w','Position',[60 80 1400 780]);
tiledlayout(f2,2,3,'TileSpacing','compact');nexttile;imshow(P,[0 1]);title('Reference');
for M=views
    b=load(fullfile(outputDir,'experiment',sprintf('moduleB_%03d.mat',M)));
    nexttile;imshow(b.reconstructions.Ram_Lak,[0 1]);
    row=results(results.Views==M & results.Filter=="Ram-Lak",:);
    title(sprintf('%d views | PSNR %.2f dB | SSIM %.4f',M,row.PSNR_dB,row.SSIM));
end
sgtitle('Module B and C: Ram-Lak at cutoff 1, fixed display range 0 to 1');
exportgraphics(f2,fullfile(outputDir,'visible_sparse_views.png'),'Resolution',180);drawnow;
b=load(fullfile(outputDir,'experiment','moduleB_180.mat'));
f3=figure('Name','EEE495 Step 3 Filter comparison at 180 views','Color','w','Position',[80 100 1400 780]);
tiledlayout(f3,2,3,'TileSpacing','compact');
methods={'none','Ram-Lak','Shepp-Logan','Cosine','Hann'};
for k=1:5
    nexttile;im=b.reconstructions.(matlab.lang.makeValidName(methods{k}));
    if k==1,imshow(im,[]);else,imshow(im,[0 1]);end
    row=results(results.Views==180 & results.Filter==string(methods{k}),:);
    title(sprintf('%s | MSE %.6f',methods{k},row.MSE));
end
nexttile;imshow(b.reconstructions.RamLak_cutoff06,[0 1]);
legacy=results(results.Views==180 & results.Cutoff==0.6,:);
title(sprintf('Ram-Lak cutoff 0.6 | MSE %.6f',legacy.MSE));
sgtitle('180 views: common cutoff 1, with original cutoff 0.6 shown separately');
exportgraphics(f3,fullfile(outputDir,'visible_filters.png'),'Resolution',180);drawnow;
fprintf('Original-setting reproduction: MSE %.10f, rounded to five decimals %.5f\n',legacy.MSE,legacy.MSE);
disp(results(results.Views==180,:));
fprintf('Saved evidence folder:\n%s\n',outputDir);
fprintf('VISIBLE VALIDATION COMPLETE\n');diary off;
end
