function results = run_week6_integration(outputDir, roiFile)
% Week 6: four view counts x six FBP cases on the noiseless phantom (24 rows).
% Pixel units, reference range [0,1]. Without roiFile the fixed phantom ROIs
% are used, so CNR is always reported.
root=fileparts(fileparts(mfilename('fullpath')));
oldPath=path; pathGuard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'));
if nargin<1
    outputDir=fullfile(root,'results','runs',['week6_' datestr(now,'yyyymmdd_HHMMSS')]);
end
if nargin<2, roiFile=''; end
assert(~isfolder(outputDir), 'Choose a new output folder to preserve prior runs.');
mkdir(outputDir);
diary(fullfile(outputDir,'run_log.txt'));
cleanup=onCleanup(@() diary('off'));
fprintf('New integration run: %s\nMATLAB: %s\n',datestr(now,30),version);
ver
N=256; reference=double(phantom('Modified Shepp-Logan',N));
[signalMask,backgroundMask]=phantom_rois(N);
if ~isempty(roiFile)
    masks=load(roiFile,'signalMask','backgroundMask');
    signalMask=masks.signalMask; backgroundMask=masks.backgroundMask;
end
viewCounts=[18 45 90 180];
methods={'none','Ram-Lak','Shepp-Logan','Cosine','Hann'};
rows=repmat(struct('Views',0,'Filter',"",'Cutoff',0,'MSE',0, ...
    'PSNR_dB',0,'SSIM',0,'CNR',NaN,'CNRStatus',""),0,1); index=0;
for M=viewCounts
    theta=(0:M-1)*(180/M);
    [sinogram_data,xp]=radon(reference,theta);
    assert(size(sinogram_data,2)==M && size(sinogram_data,1)==numel(xp));
    assert(all(isfinite(sinogram_data(:))) && all(diff(theta)>0));
    acquisition=struct('geometry','parallel-beam','views',M,'N',N, ...
        'dose_model','none','detector_units','pixels','reference_range',1);
    save(fullfile(outputDir,sprintf('moduleA_%03d.mat',M)), ...
        'reference','sinogram_data','theta','xp','N','acquisition');
    reconstructions=struct();
    for k=1:numel(methods)
        method=methods{k}; cutoff=1;
        reconstruction=iradon(sinogram_data,theta,'linear',method,cutoff,N);
        q=evaluate_pair(reference,reconstruction,signalMask,backgroundMask);
        index=index+1;
        rows(index)=struct('Views',M,'Filter',string(method),'Cutoff',cutoff, ...
            'MSE',q.MSE,'PSNR_dB',q.PSNR_dB,'SSIM',q.SSIM, ...
            'CNR',q.CNR,'CNRStatus',q.CNRStatus);
        reconstructions.(matlab.lang.makeValidName(method))=reconstruction;
    end
    reconstruction=iradon(sinogram_data,theta,'linear','Ram-Lak',0.6,N);
    q=evaluate_pair(reference,reconstruction,signalMask,backgroundMask);
    index=index+1;
    rows(index)=struct('Views',M,'Filter',"Ram-Lak original setting",'Cutoff',0.6, ...
        'MSE',q.MSE,'PSNR_dB',q.PSNR_dB,'SSIM',q.SSIM, ...
        'CNR',q.CNR,'CNRStatus',q.CNRStatus);
    reconstructions.RamLak_cutoff06=reconstruction;
    save(fullfile(outputDir,sprintf('moduleB_%03d.mat',M)), ...
        'reference','reconstructions','theta','xp','N','acquisition', ...
        'signalMask','backgroundMask');
    fig=figure('Visible','off','Color','white');
    subplot(1,3,1);imshow(reference,[0 1]);title('Reference');
    subplot(1,3,2);imshow(reconstructions.none,[]);title('Unfiltered autoscale');
    subplot(1,3,3);imshow(reconstructions.RamLak_cutoff06,[0 1]);title('Ram-Lak cutoff 0.6');
    exportgraphics(fig,fullfile(outputDir,sprintf('comparison_%03d.png',M)));
    close(fig);
end
results=struct2table(rows);
writetable(results,fullfile(outputDir,'metrics.csv'));
matlabVersion=version; toolboxVersions=ver; generatedAt=datestr(now,30);
save(fullfile(outputDir,'evaluation.mat'),'results','matlabVersion', ...
    'toolboxVersions','generatedAt','roiFile','signalMask','backgroundMask');
disp(results);
end
