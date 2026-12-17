function out = RUN_DEMO()
% EEE 495 | Real CT when available, otherwise a synthetic phantom, one simulated measurement, five reconstructions.
% Save beside the existing ModuleA, ModuleB, ModuleC directories and press Run.
% No precomputed reconstructions or result tables are loaded.
root=fileparts(mfilename('fullpath'));
prev=path; restorePath=onCleanup(@()path(prev)); %#ok<NASGU>
addpath(fullfile(root,'ModuleA'),fullfile(root,'ModuleB','core'),fullfile(root,'ModuleC','core'));
out='';
dataDir=fullfile(root,'ModuleA','data');
files={};
if isfolder(dataDir)
    listing=dir(fullfile(dataDir,'*'));
    namesInFolder={listing(~[listing.isdir]).name};
    files=sort(namesInFolder(endsWith(namesInFolder,'.dcm','IgnoreCase',true)));
end
useCT=~isempty(files);
if useCT
    idx=1;
    if numel(files)>1
        [idx,ok]=listdlg('Name','EEE 495 | CT', ...
            'PromptString','Gösterilecek CT kesitini seçin', ...
            'ListString',files,'SelectionMode','single','ListSize',[460 340], ...
            'OKString','Çalıştır','CancelString','İptal');
        if ~ok || isempty(idx)
            disp('Demo iptal edildi.');
            return
        end
    end
    slice=files{idx};
    file=fullfile(dataDir,slice);
end
required={'radon','iradon','ssim','poissrnd','imfill','bwareafilt'};
if useCT
    required=[required {'dicomread','dicominfo'}];
    refTitle='Reference CT'; detail='DICOM  /  2 x 2 averaging';
    footer='CT display: -1000 to +500 HU';
    region='Body'; N=256; window=[0 0.030];
else
    required=[required {'phantom'}];
    slice='Modified Shepp-Logan';
    refTitle='Reference phantom'; detail='Modified Shepp-Logan';
    footer='Synthetic phantom    |    No DICOM required';
    region='Object'; N=257; window=[0 0.020];
end
for name=required
    assert(~isempty(which(name{1})),'Missing %s. Check Image Processing and Statistics toolboxes.',name{1});
end
views=45; photons=100000; seed=73301; iterations=60; lambda=1.9;
% Fixed intensity window for visual comparison. Metrics use unclipped images.
bg=[0.035 0.075 0.12]; white=[0.94 0.97 1];
teal=[0.35 0.90 0.78]; gold=[1 0.75 0.42]; muted=[0.74 0.82 0.91];
timer=tic;
if useCT
    try
        [mu,dx,mask]=read_ct_reference(file);
        assert(isequal(size(mu),[256 256]) && any(mask(:)),'Expected a 512 x 512 CT slice with a body region.');
    catch err
        error('CTDemo:InvalidSlice','%s okunamadi. Tek kareli 512 x 512 CT DICOM secin. %s',slice,err.message);
    end
end
fig=figure('Name','EEE 495  |  Low-dose CT  |  Live reconstruction', ...
    'NumberTitle','off','Color',bg,'Units','normalized','Position',[.025 .08 .95 .83], ...
    'MenuBar','none','ToolBar','none','WindowStyle','normal','Visible','on');
try, fig.WindowState='maximized'; catch, end
tl=tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');
heading=sprintf('LOW-DOSE CT    /    %d views    /    %d photons per ray    /    %d x %d',views,photons,N,N);
heading=[heading '    /    ' slice];
title(tl,heading,'FontSize',16,'FontWeight','bold','Color',white,'Interpreter','none');
subtitle(tl,'A   /   Preparing reference and simulating projection data ...','FontSize',12,'Color',teal,'Interpreter','none');
xlabel(tl,[footer '    |    Student simulation only. Not for diagnosis.'], ...
    'FontSize',10,'Color',muted,'Interpreter','none');
drawnow
fprintf('A | %s | %d views | I0=%g\n',slice,views,photons);
if ~useCT
    % Same physical model as ModuleA/gateA, without the 180-view validation.
    mu=0.02*max(phantom('Modified Shepp-Logan',N),0);
    dx=256/(N-1);
    mask=object_mask(mu);
end
assert(isequal(size(mu),[N N]) && any(mask(:)),'Invalid reference.');
showImage(tl,1,mu,window,refTitle,detail,white,muted);
drawnow
S=forwardA(mu,dx,views,photons,seed);
ax=nexttile(tl,2);
imagesc(ax,S.theta,S.s_mm,S.p); axis(ax,'xy'); axis(ax,'square');
colormap(ax,parula(256)); set(ax,'XColor',muted,'YColor',muted,'FontSize',9,'Box','off');
xlabel(ax,'Angle (deg)','Color',muted); ylabel(ax,'Detector (mm)','Color',muted);
title(ax,'A   /   Sinogram','FontSize',13,'Color',teal);
subtitle(ax,'Poisson noise','FontSize',10,'Color',muted);
 subtitle(tl,'B   /   Filtered backprojection from the same sinogram ...','FontSize',12,'Color',teal,'Interpreter','none'); drawnow
filters={'ram-lak','shepp-logan','cosine','hann'};
names={'Ram-Lak','Shepp-Logan','Cosine','Hann','SIRT'};
values=zeros(5,4); images=zeros(S.N,S.N,5);
for k=1:4
    fprintf('B | %s\n',names{k});
    images(:,:,k)=reconstruct_fbp_custom(S.p/S.dx,S.theta,filters{k},1,S.N);
    values(k,:)=scores(mu,images(:,:,k),mask);
    showImage(tl,4+k,images(:,:,k),window,['B   /   ' names{k}], ...
        metricText(values(k,:)),teal,muted);
    drawnow
end
subtitle(tl,sprintf('C   /   SIRT reconstruction ...    %d iterations    /    lambda = %.1f',iterations,lambda),'FontSize',12,'Color',teal,'Interpreter','none');
drawnow
fprintf('C | SIRT | %d iterations | lambda %.1f\n',iterations,lambda);
[X,info]=reconstruct_sirt(S,iterations,lambda,[]);
images(:,:,5)=X;
values(5,:)=scores(mu,X,mask);
assert(all(isfinite(values(:))) && all(isfinite(info.residual)),'Non-finite demo result.');
showImage(tl,3,X,window,'C   /   SIRT',metricText(values(5,:)),gold,muted);
ax=nexttile(tl,4);
semilogy(ax,1:iterations,max(info.residual(:),eps),'Color',gold,'LineWidth',2.2);
set(ax,'Color',bg,'XColor',muted,'YColor',muted,'GridColor',muted, ...
    'GridAlpha',.17,'FontSize',9,'Box','off','YMinorGrid','off');
axis(ax,'square'); xlim(ax,[1 iterations]); grid(ax,'on');
xlabel(ax,'Iteration','Color',muted);
title(ax,'C   /   Relative residual','Color',gold,'FontSize',13);
subtitle(ax,'Measurement mismatch','Color',muted,'FontSize',10);
elapsed=toc(timer);
subtitle(tl,sprintf('%s metrics   /   PSNR and SSIM     |     SIRT   %d iterations, lambda %.1f     |     %.1f s',region,iterations,lambda,elapsed),'FontSize',12,'Color',teal,'Interpreter','none');
drawnow
T=array2table(values,'VariableNames',{'PSNR_body_dB','SSIM_body','PSNR_full_dB','SSIM_full'});
if ~useCT, T.Properties.VariableNames(1:2)={'PSNR_object_dB','SSIM_object'}; end
T=addvars(T,string(names(:)),'Before',1,'NewVariableNames','Method');
T.Source=repmat(string(slice),height(T),1);
disp(T);
% Keep the live figure available even if the output directory is read-only.
try
    out=fullfile(root,'DEMO_RESULTS',datestr(now,'yyyymmdd_HHMMSS_FFF'));
    if isfolder(out), out=tempname(fullfile(root,'DEMO_RESULTS')); end
    mkdir(out);
    writetable(T,fullfile(out,'metrics.csv'));
    save(fullfile(out,'demo.mat'),'mu','S','images','T','info','mask','slice','useCT','iterations','lambda','elapsed','-v7');
    exportgraphics(fig,fullfile(out,'comparison.png'),'Resolution',160,'BackgroundColor',bg);
    fprintf('Demo complete. Results: %s\n',out);
catch err
    warning('CTDemo:Export','Results may be incomplete. %s',err.message);
end
end

function v=scores(mu,x,mask)
q=evaluate_inside(mu,x,mask);
r=evaluate_pair(mu,x);
v=[q.PSNR_dB q.SSIM r.PSNR_dB r.SSIM];
end

function s=metricText(v)
s=sprintf('%.2f dB   /   SSIM %.3f',v(1),v(2));
end

function showImage(tl,slot,x,window,name,detail,color,muted)
ax=nexttile(tl,slot); imagesc(ax,x,window); colormap(ax,gray(256));
axis(ax,'image'); set(ax,'XTick',[],'YTick',[],'XColor','none','YColor','none');
title(ax,name,'Color',color,'FontSize',13,'Interpreter','none');
subtitle(ax,detail,'Color',muted,'FontSize',10,'Interpreter','none');
end
