function plot_sweep(gains,subject)
% Summary figures of a sweep: the gain of SIRT over the best FBP filter
% against the number of views, one line per dose. Two files: whole image,
% and inside the object. subject is 'phantom' or 'ct'.
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<2, subject='phantom'; end
switch subject
    case 'phantom', prefix='sweep'; about='Phantom, N = 257'; object='object (49% of the image)';
    case 'ct',      prefix='sweep_ct'; about='One LIDC-IDRI CT slice (upper abdomen), N = 256'; object='body';
    otherwise, error('Unknown subject %s.',subject);
end
if nargin<1 || isempty(gains)
    gains=readtable(fullfile(root,'results','tables',[prefix '_gains.csv']),'TextType','string');
end
draw(gains,["PSNR","SSIM"],'SIRT against the best of four FBP filters',about, ...
    fullfile(root,'results','figures',[prefix '_summary.png']));
draw(gains,["PSNR_inside","SSIM_inside"],['SIRT against the best of four FBP filters, inside the ' object],about, ...
    fullfile(root,'results','figures',[prefix '_summary_inside.png']));
end

function draw(gains,metrics,heading,about,file)
ramp=["#0e3d7e","#1b64be","#338ced","#84b9f3"];       % dark = more photons
marks='osd^'; doses=[Inf 1e5 1e4 1e3];
names=["No noise","10^5 photons","10^4 photons","10^3 photons"];
fig=figure('Visible','off','Color','w','Position',[50 50 1250 560]);
try theme(fig,'light'); catch, end
t=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for metric=metrics
    isPSNR=startsWith(metric,"PSNR"); label="SSIM"; digits='%.3f'; if isPSNR, label="PSNR"; digits='%.1f'; end
    ax=nexttile(t); hold(ax,'on'); grid(ax,'on'); h=gobjects(1,4);
    g=gains(gains.Metric==metric,:);
    e=g.Gain_std; e(isnan(e))=0;
    low=min(g.Gain_mean-e); high=max(g.Gain_mean+e); pad=0.08*(high-low);
    limits=[min(low,0)-2*pad high+pad];
    patch(ax,[25 215 215 25],[limits(1) limits(1) 0 0],[0.94 0.94 0.94],'EdgeColor','none');
    yline(ax,0,'-','Color','#666666','LineWidth',1.2);
    lost=g.Views(g.Gain_mean<0); name=numel(lost)==numel(unique(lost));   % label losses if there is room
    for d=1:4
        s=sortrows(g(g.I0==doses(d),:),'Views');
        if d>1
            errorbar(ax,s.Views,s.Gain_mean,s.Gain_std,'LineStyle','none','Color',ramp(d),'CapSize',5);
        end
        h(d)=plot(ax,s.Views,s.Gain_mean,['-' marks(d)],'Color',ramp(d),'LineWidth',2, ...
            'MarkerSize',8,'MarkerFaceColor',ramp(d),'MarkerEdgeColor',ramp(d));
        for k=find(s.Gain_mean<0 & name)'
            text(ax,s.Views(k),s.Gain_mean(k)-pad,sprintf(digits,s.Gain_mean(k)), ...
                'HorizontalAlignment','center','VerticalAlignment','middle','Color','#191919','FontSize',11);
        end
    end
    text(ax,26,limits(1)+0.5*pad,'Grey: SIRT is worse than the best FBP','Color','#555555','FontSize',11);
    set(ax,'XScale','log','XLim',[25 215],'XTick',[30 45 90 180],'XMinorTick','off','YLim',limits, ...
        'Color','w','Layer','top','GridColor','#999999','GridAlpha',0.25,'XMinorGrid','off', ...
        'XColor','#555555','YColor','#555555','FontSize',12);
    xlabel(ax,'Number of views');
    if isPSNR, ylabel(ax,'PSNR gain (dB)'); else, ylabel(ax,'SSIM gain'); end
    title(ax,label+" gain of SIRT",'Color','#191919');
    if isPSNR
        l=legend(ax,h,names,'Orientation','horizontal','Box','off','TextColor','#191919','FontSize',12);
        l.Layout.Tile='south';
    end
end
title(t,heading,'FontWeight','bold','Color','#191919');
subtitle(t,{'Best filter chosen separately for each view count, dose and metric. Mean of 10 noise seeds; bars (std) are mostly smaller than the markers.', ...
    [about ', \lambda = 1.9, 200 iterations. Student project, not for diagnosis.']},'Color','#555555');
exportgraphics(fig,file,'Resolution',160); close(fig);
end
