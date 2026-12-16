function plot_iterations(T,F,choice)
% Figures of study_iterations, drawn from its saved tables.
root=fileparts(fileparts(mfilename('fullpath'))); tables=fullfile(root,'results','tables');
if nargin<1
    T=readtable(fullfile(tables,'iteration_study.csv'),'TextType','string');
    F=readtable(fullfile(tables,'iteration_study_fbp.csv'),'TextType','string');
    choice=readtable(fullfile(tables,'sirt_settings.csv'));
end
figures=fullfile(root,'results','figures');
ramp=["#0e3d7e","#1b64be","#338ced","#84b9f3"];       % dark = more photons
doses=[Inf 1e5 1e4 1e3]; doseNames=["No noise","10^5 photons","10^4 photons","10^3 photons"];
lambdas=unique(T.Lambda)'; views=[45 180];
note='Student project, not for diagnosis. Phantom, N = 257.';

% 1. Quality against iteration at the chosen lambda.
[fig,t]=canvas(2,2,[1250 820]);
labels={'PSNR (dB)','SSIM'}; columns={'PSNR_mean','SSIM_mean'};
for m=1:2
    for v=views
        ax=panel(t); h=gobjects(1,4);
        for d=1:4
            s=T(T.Source=="radon"&T.Views==v&T.I0==doses(d)&T.Lambda==choice.Lambda,:);
            h(d)=plot(ax,s.Iteration,s.(columns{m}),'-','Color',ramp(d),'LineWidth',2);
            [y,i]=max(s.(columns{m}));
            plot(ax,s.Iteration(i),y,'o','MarkerSize',8,'MarkerFaceColor',ramp(d),'MarkerEdgeColor','w');
            f=F(F.Source=="radon"&F.Views==v&F.I0==doses(d)&F.Filter=="hann",:);
            plot(ax,[1 500],f.(columns{m})*[1 1],':','Color',ramp(d),'LineWidth',1.2);
        end
        xline(ax,choice.Iteration,'-','Color','#666666');
        title(ax,sprintf('%d views',v)); ylabel(ax,labels{m}); xlabel(ax,'Iteration');
        if m==2, ylim(ax,[0 1]); else, ylim(ax,[8 32]); end
        if m==1 && v==45, legend(ax,h,doseNames,'Location','northwest','Box','off','TextColor','#191919'); end
    end
end
heading(t,sprintf('SIRT quality against iteration, \\lambda = %g',choice.Lambda), ...
    sprintf('Dot: best iteration (at 500: still rising). Dotted: FBP Hann on the same data. Vertical line: chosen count, %d. %s',choice.Iteration,note));
finish(fig,figures,'iteration_quality.png');

% 2. Residual and PSNR for each lambda.
[fig,t]=canvas(2,2,[1250 820]);
for m=1:2
    for v=views
        ax=panel(t); h=gobjects(1,numel(lambdas));
        dose=Inf; column='RelativeResidual'; if m==2, dose=1e4; column='PSNR_mean'; end
        for k=1:numel(lambdas)
            s=T(T.Source=="radon"&T.Views==v&T.I0==dose&T.Lambda==lambdas(k),:);
            h(k)=plot(ax,s.Iteration,s.(column),'-','Color',ramp(5-k),'LineWidth',2);
        end
        xlabel(ax,'Iteration');
        if m==1
            set(ax,'YScale','log'); ylabel(ax,'Residual ||b-Ax|| / ||b||'); title(ax,sprintf('%d views, no noise',v));
            if v==45, legend(ax,h,"\lambda = "+lambdas,'Location','southwest','Box','off','TextColor','#191919'); end
        else
            ylabel(ax,'PSNR (dB)'); title(ax,sprintf('%d views, 10^4 photons',v)); xline(ax,choice.Iteration,'-','Color','#666666');
        end
    end
end
heading(t,'Effect of the relaxation factor',note);
finish(fig,figures,'iteration_relaxation.png');

% 3. radon sinogram against the exact sinogram.
[fig,t]=canvas(1,2,[1250 470]);
for v=views
    ax=panel(t); h=gobjects(1,5);
    for d=1:4
        for source=["radon","exact"]
            s=T(T.Source==source&T.Views==v&T.I0==doses(d)&T.Lambda==choice.Lambda,:);
            style='-'; if source=="exact", style='--'; end
            p=plot(ax,s.Iteration,s.PSNR_mean,style,'Color',ramp(d),'LineWidth',1.8);
            if source=="radon", h(d)=p; elseif d==1, h(5)=p; end
        end
    end
    xline(ax,choice.Iteration,'-','Color','#666666'); ylim(ax,[8 32]);
    title(ax,sprintf('%d views',v)); ylabel(ax,'PSNR (dB)'); xlabel(ax,'Iteration');
    if v==45, legend(ax,h,[doseNames,"Dashed: exact"],'Location','northwest','Box','off','TextColor','#191919'); end
end
heading(t,sprintf('Solid: radon sinogram. Dashed: exact ellipse sinogram (\\lambda = %g)',choice.Lambda),note);
finish(fig,figures,'iteration_exact_sinogram.png');

% 4. Too few and too many iterations at the lowest dose (recomputed).
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'..','ModuleA'));
[S,mu]=gateA(257); S=doseA(S,1e3,50401);              % first realisation of the study
show=[14 80 choice.Iteration 500];
[~,info]=reconstruct_sirt(S,500,choice.Lambda,[],'keep',show);
[fig,t]=canvas(1,5,[1650 420]);
ax=nexttile(t); imshow(mu,[0 0.02],'Parent',ax); title(ax,'Reference');
for k=1:numel(show)
    X=reshape(info.images(:,k),S.N,S.N); q=evaluate_pair(mu,X);
    ax=nexttile(t); imshow(X,[0 0.02],'Parent',ax);
    title(ax,{sprintf('%d iterations',show(k)),sprintf('PSNR %.1f dB   SSIM %.2f',q.PSNR_dB,q.SSIM)});
end
heading(t,sprintf('180 views, 10^3 photons, \\lambda = %g',choice.Lambda),note);
finish(fig,figures,'iteration_images.png');
end

function [fig,t]=canvas(r,c,s)
fig=figure('Visible','off','Color','w','Position',[50 50 s]);
try, theme(fig,'light'); catch, end
t=tiledlayout(fig,r,c,'TileSpacing','compact','Padding','compact');
end
function ax=panel(t)
ax=nexttile(t); hold(ax,'on'); grid(ax,'on');
set(ax,'XScale','log','XLim',[1 500],'XTick',[1 10 100 500],'Color','w','GridColor','#999999', ...
    'GridAlpha',0.25,'XMinorGrid','off','YMinorGrid','off','XColor','#666666','YColor','#666666','FontSize',11);
end
function heading(t,a,b)
title(t,a,'FontWeight','bold','Color','#191919'); subtitle(t,b,'Color','#666666');
end
function finish(fig,folder,name)
exportgraphics(fig,fullfile(folder,name),'Resolution',140); close(fig);
end
