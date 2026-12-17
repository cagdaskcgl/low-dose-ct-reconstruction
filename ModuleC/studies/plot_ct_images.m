function plot_ct_images
% Body mask, and reference / best FBP / SIRT at 45 views and 1e4 photons.
% The best FBP is the filter with the highest mean PSNR in the saved sweep;
% if another filter is best in SSIM, it is shown as well.
root=fileparts(fileparts(mfilename('fullpath'))); figures=fullfile(root,'results','figures');
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'..','ModuleA'),fullfile(root,'..','ModuleB','core'));
[mu,dx,mask]=read_ct_reference; hu=@(x) 1000*(x/0.02-1);
note='LIDC-IDRI-0001, CC BY 3.0. Student project, not for diagnosis.';

[fig,t]=canvas(3,[1250 480]);
edge=bwperim(mask); g=min(1,max(0,(hu(mu)+1000)/1400)); r=g; r(edge)=1; g(edge)=0.15;
show(t,mu,[-1000 400],{'Reference','-1000 to 400 HU'});
ax=nexttile(t); imshow(cat(3,r,g,g),'Parent',ax); title(ax,{'Mask outline',''},'FontWeight','normal','FontSize',12);
ax=nexttile(t); imshow(mask,'Parent',ax); title(ax,{'Body mask',sprintf('%.1f%% of the image',100*mean(mask(:)))},'FontWeight','normal','FontSize',12);
heading(t,'Body mask of the CT slice: above -500 HU, largest piece, holes filled',note);
finish(fig,fullfile(figures,'ct_body_mask.png'));

gains=readtable(fullfile(root,'results','tables','sweep_ct_gains.csv'),'TextType','string');
here=gains(gains.Views==45&gains.I0==1e4,:);
best=unique([here.BestFBP(here.Metric=="PSNR");here.BestFBP(here.Metric=="SSIM")],'stable');
G=forwardA(mu,dx,180,Inf,495); p=1:4:180; G.theta=G.theta(p); G.clean=G.clean(:,p);
S=doseA(G,1e4,73301);                                   % first seed of the sweep
[R,images]=sweep_methods(mu,S,system_matrix(S.N,S.theta,S.xp),mask);
names=[best;"SIRT"]; window=[-500 500];
[fig,t]=canvas(1+numel(names),[420*(1+numel(names)) 530]);
show(t,mu,window,{'Reference','',''});
for n=names'
    k=find(R.Method==n);
    show(t,images{k},window,{replace(n,["ram-lak","shepp-logan","cosine","hann"],["Ram-Lak","Shepp-Logan","Cosine","Hann"]), ...
        sprintf('Whole image: %.1f dB, SSIM %.3f',R.PSNR(k),R.SSIM(k)), ...
        sprintf('Inside body: %.1f dB, SSIM %.3f',R.PSNR_inside(k),R.SSIM_inside(k))});
end
heading(t,'45 views, 10^4 photons, -500 to 500 HU',note);
finish(fig,fullfile(figures,'ct_45views_1e4.png'));

    function show(t,x,w,label)
        ax=nexttile(t); imshow(hu(x),w,'Parent',ax); title(ax,label,'FontWeight','normal','FontSize',12);
    end
end

function [fig,t]=canvas(n,s)
fig=figure('Visible','off','Color','w','Position',[50 50 s]);
try theme(fig,'light'); catch, end
t=tiledlayout(fig,1,n,'TileSpacing','compact','Padding','compact');
end
function heading(t,a,b)
title(t,a,'FontWeight','bold','Color','#191919'); subtitle(t,b,'Color','#555555');
end
function finish(fig,file)
exportgraphics(fig,file,'Resolution',160); close(fig);
end
