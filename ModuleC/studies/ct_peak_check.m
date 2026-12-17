function T=ct_peak_check
% Does the metal clip, which sets the full scale, decide the SSIM result?
% First seed of every CT condition, full scale 0.0814 mm^-1 (the reference
% maximum) and 0.04 mm^-1 (1000 HU). PSNR gains do not depend on the scale,
% so only SSIM is listed. The best FBP filter is chosen again for each scale.
root=fileparts(fileparts(mfilename('fullpath')));
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'..','ModuleA'),fullfile(root,'..','ModuleB','core'));
[mu,dx,mask]=read_ct_reference; G=forwardA(mu,dx,180,Inf,495);
views=[180 90 45 30]; doses=[Inf 1e5 1e4 1e3]; rows={};
for v=1:4
    p=1:180/views(v):180; B=G; B.theta=G.theta(p); B.clean=G.clean(:,p);
    A=system_matrix(B.N,B.theta,B.xp);
    for d=1:4
        [~,images]=sweep_methods(mu,doseA(B,doses(d),70000+1000*v+100*d+1),A,mask);
        for peak=[max(mu(:)) 0.04]
            s=zeros(2,5); use=[1:4 9];
            for k=1:5
                q=evaluate_pair(mu,images{use(k)},[],[],peak); in=evaluate_inside(mu,images{use(k)},mask,peak);
                s(:,k)=[q.SSIM;in.SSIM];
            end
            rows(end+1,:)={views(v),doses(d),peak,max(s(1,1:4)),s(1,5),s(1,5)-max(s(1,1:4)), ...
                max(s(2,1:4)),s(2,5),s(2,5)-max(s(2,1:4))}; %#ok<AGROW>
        end
    end
end
T=cell2table(rows,'VariableNames',{'Views','I0','FullScale','BestFBP_SSIM','SIRT_SSIM','Gain', ...
    'BestFBP_SSIM_inside','SIRT_SSIM_inside','Gain_inside'});
writetable(T,fullfile(root,'results','tables','ct_peak_check.csv')); disp(T);
end
