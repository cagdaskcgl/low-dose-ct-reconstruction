function [T,F,choice]=study_iterations(realisations)
% Week 11-12: image quality against iteration number and relaxation.
%
% Phantom, N = 257, 45 and 180 views, I0 = Inf, 1e5, 1e4, 1e3.
% Two sinograms: Module A radon model, and the exact ellipse formula
% (analyticA), which shares no discretisation with the solver.
% All settings of one condition see the same noisy sinograms.
% Seeds start at 50000; the Week 12 sweep must use other seeds.
%
% Writes the tables iteration_*.csv and the figures iteration_*.png.
if nargin<1, realisations=3; end
lambdas=[0.5 1 1.5 1.9]; views=[45 180]; doses=[Inf 1e5 1e4 1e3];
keep=[1 2 3 5 7 10 14 20 25 30 40 50 60 80 100 130 160 200 250 300 400 500];
root=fileparts(fileparts(mfilename('fullpath')));
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'..','ModuleA'),fullfile(root,'..','ModuleB','core'));
tables=fullfile(root,'results','tables');

[G,mu,exact]=gateA(257); rows={}; fbp={}; started=tic;
for v=views
    pick=1:180/v:180;
    base=G; base.theta=G.theta(pick); base.clean=G.clean(:,pick);
    A=system_matrix(base.N,base.theta,base.xp);
    for source=["radon","exact"]
        if source=="exact", base.clean=max(exact(:,pick),0); end
        for d=1:numel(doses)
            n=realisations; if isinf(doses(d)), n=1; end
            psnr=zeros(numel(keep),numel(lambdas),n); ssimv=psnr; res=psnr;
            fp=zeros(4,n); fs=fp; filters=["ram-lak","shepp-logan","cosine","hann"];
            for k=1:n
                S=doseA(base,doses(d),50000+100*d+k);       % paired across views, sources, lambda
                for f=1:4
                    q=evaluate_pair(mu,reconstruct_fbp_custom(S.p/S.dx,S.theta,char(filters(f)),1,S.N));
                    fp(f,k)=q.PSNR_dB; fs(f,k)=q.SSIM;
                end
                for m=1:numel(lambdas)
                    [~,info]=reconstruct_sirt(S,max(keep),lambdas(m),A,'keep',keep);
                    res(:,m,k)=info.residual(keep);
                    for i=1:numel(keep)
                        q=evaluate_pair(mu,reshape(info.images(:,i),S.N,S.N));
                        psnr(i,m,k)=q.PSNR_dB; ssimv(i,m,k)=q.SSIM;
                    end
                end
            end
            for m=1:numel(lambdas)
                for i=1:numel(keep)
                    rows(end+1,:)={source,v,doses(d),lambdas(m),keep(i),n,mean(psnr(i,m,:)), ...
                        std(psnr(i,m,:)),mean(ssimv(i,m,:)),std(ssimv(i,m,:)),mean(res(i,m,:))}; %#ok<AGROW>
                end
            end
            for f=1:4
                fbp(end+1,:)={source,v,doses(d),filters(f),n,mean(fp(f,:)),mean(fs(f,:))}; %#ok<AGROW>
            end
            fprintf('%s, %d views, I0 = %g done (%.0f s)\n',source,v,doses(d),toc(started));
        end
    end
end
T=cell2table(rows,'VariableNames',{'Source','Views','I0','Lambda','Iteration','Realisations', ...
    'PSNR_mean','PSNR_std','SSIM_mean','SSIM_std','RelativeResidual'});
F=cell2table(fbp,'VariableNames',{'Source','Views','I0','Filter','Realisations','PSNR_mean','SSIM_mean'});
[choice,losses]=select_sirt_settings(T);
writetable(T,fullfile(tables,'iteration_study.csv'));
writetable(F,fullfile(tables,'iteration_study_fbp.csv'));
writetable(losses,fullfile(tables,'iteration_losses.csv'));
writetable(choice(:,{'Lambda','Iteration'}),fullfile(tables,'sirt_settings.csv'));
disp(choice);
plot_iterations(T,F,choice);
end
