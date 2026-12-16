function [summary,gains]=summarise_sweep(runs)
% Means, standard deviations and SIRT gains from the table of single runs.
%
% summary: one row per condition and method.
% gains: one row per condition and metric. The best FBP filter is the one
% with the highest mean in that condition, chosen separately for each of the
% four metrics (PSNR, SSIM, and both inside the object). It is picked after seeing the results, which favours FBP.
% Gains are SIRT minus FBP on the same sinogram; Gain_std is their spread
% over the seeds. SeedsWon counts the seeds where SIRT is higher.
% The std is NaN for noiseless data, which has a single run.
runs.Method=string(runs.Method);
keys=unique(runs(:,{'Views','I0'}),'rows','stable'); methods=unique(runs.Method,'stable');
plain=["FBP ram-lak","FBP shepp-logan","FBP cosine","FBP hann"]; clipped=plain+", negatives 0";
metrics=["PSNR","SSIM","PSNR_inside","SSIM_inside"];
S={}; G={};
for c=1:height(keys)
    here=runs(runs.Views==keys.Views(c)&runs.I0==keys.I0(c),:);
    n=numel(unique(here.Seed));
    get=@(method,metric) here.(metric)(here.Method==method);     % ordered by seed
    for m=methods'
        row={keys.Views(c),keys.I0(c),m,n};
        for metric=metrics
            x=get(m,metric); assert(numel(x)==n); row=[row {mean(x),spread(x)}]; %#ok<AGROW>
        end
        S(end+1,:)=row; %#ok<AGROW>
    end
    for metric=metrics
        sirt=get("SIRT",metric); free=get("SIRT, negatives allowed",metric);
        [b,x]=best(plain,metric,get); [bc,xc]=best(clipped,metric,get);
        g=sirt-x; gc=sirt-xc;
        G(end+1,:)={keys.Views(c),keys.I0(c),metric,n,b,mean(x),mean(sirt),mean(g),spread(g),nnz(g>0), ...
            bc,mean(xc),mean(gc),spread(gc),nnz(gc>0),mean(free),mean(free-x)}; %#ok<AGROW>
    end
end
summary=cell2table(S,'VariableNames',{'Views','I0','Method','Realisations', ...
    'PSNR_mean','PSNR_std','SSIM_mean','SSIM_std', ...
    'PSNR_inside_mean','PSNR_inside_std','SSIM_inside_mean','SSIM_inside_std'});
gains=cell2table(G,'VariableNames',{'Views','I0','Metric','Realisations','BestFBP','BestFBP_mean', ...
    'SIRT_mean','Gain_mean','Gain_std','SeedsWon','BestClippedFBP','BestClippedFBP_mean', ...
    'GainOverClipped_mean','GainOverClipped_std','SeedsWonOverClipped','SIRTfree_mean','SIRTfree_gain'});
end

function [name,x]=best(names,metric,get)
m=arrayfun(@(a) mean(get(a,metric)),names); [~,i]=max(m);
name=names(i); x=get(name,metric);
end
function s=spread(x)
s=NaN; if numel(x)>1, s=std(x); end
end
