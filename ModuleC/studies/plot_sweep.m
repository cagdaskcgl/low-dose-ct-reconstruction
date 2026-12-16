function plot_sweep(gains)
% One summary figure of sweep_dose_views: the gain of SIRT over the best FBP
% filter against the number of views, one line per dose.
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1
    gains=readtable(fullfile(root,'results','tables','sweep_gains.csv'),'TextType','string');
end
ramp=["#0e3d7e","#1b64be","#338ced","#84b9f3"];       % dark = more photons
marks='osd^'; doses=[Inf 1e5 1e4 1e3];
names=["No noise","10^5 photons","10^4 photons","10^3 photons"];
fig=figure('Visible','off','Color','w','Position',[50 50 1250 560]);
try, theme(fig,'light'); catch, end
t=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for metric=["PSNR","SSIM"]
    ax=nexttile(t); hold(ax,'on'); grid(ax,'on'); h=gobjects(1,4);
    g=gains(gains.Metric==metric,:);
    e=g.Gain_std; e(isnan(e))=0;
    low=min(g.Gain_mean-e); high=max(g.Gain_mean+e); pad=0.08*(high-low);
    limits=[min(low,0)-2*pad high+pad];
    patch(ax,[25 215 215 25],[limits(1) limits(1) 0 0],[0.94 0.94 0.94],'EdgeColor','none');
    yline(ax,0,'-','Color','#666666','LineWidth',1.2);
    for d=1:4
        s=sortrows(g(g.I0==doses(d),:),'Views');
        if d>1
            errorbar(ax,s.Views,s.Gain_mean,s.Gain_std,'LineStyle','none','Color',ramp(d),'CapSize',5);
        end
        h(d)=plot(ax,s.Views,s.Gain_mean,['-' marks(d)],'Color',ramp(d),'LineWidth',2, ...
            'MarkerSize',8,'MarkerFaceColor',ramp(d),'MarkerEdgeColor',ramp(d));
        for k=find(s.Gain_mean<0)'                    % name every loss
            text(ax,s.Views(k),s.Gain_mean(k)-pad,sprintf('%.1f',s.Gain_mean(k)), ...
                'HorizontalAlignment','center','VerticalAlignment','middle','Color','#191919','FontSize',11);
        end
    end
    text(ax,26,limits(1)+0.5*pad,'Grey: SIRT is worse than the best FBP','Color','#555555','FontSize',11);
    set(ax,'XScale','log','XLim',[25 215],'XTick',[30 45 90 180],'XMinorTick','off','YLim',limits, ...
        'Color','w','Layer','top','GridColor','#999999','GridAlpha',0.25,'XMinorGrid','off', ...
        'XColor','#555555','YColor','#555555','FontSize',12);
    xlabel(ax,'Number of views');
    if metric=="PSNR", ylabel(ax,'PSNR gain (dB)'); else, ylabel(ax,'SSIM gain'); end
    title(ax,metric+" gain of SIRT",'Color','#191919');
    if metric=="PSNR", legend(ax,h,names,'Location','northeast','Box','off','TextColor','#191919'); end
end
title(t,'SIRT against the best of four FBP filters','FontWeight','bold','Color','#191919');
subtitle(t,{'Best filter chosen separately for each view count, dose and metric. Mean of 10 noise seeds; bars (std) are mostly smaller than the markers.', ...
    'Phantom, N = 257, \lambda = 1.9, 200 iterations. Student project, not for diagnosis.'},'Color','#555555');
exportgraphics(fig,fullfile(root,'results','figures','sweep_summary.png'),'Resolution',160); close(fig);
end
