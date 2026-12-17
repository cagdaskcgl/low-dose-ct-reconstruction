function [T,C]=demo_system_matrix
% Accuracy, size and speed of the system matrix. Writes two tables and
% results/figures/system_matrix.png.
root=fileparts(fileparts(mfilename('fullpath')));
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'));
[T,r]=check_system_matrix([65 129 257]); disp(T);

N=256; views=[180 90 45 30]; C=zeros(4,6);
for k=1:4
    theta=(0:views(k)-1)*180/views(k); [~,xp]=radon(zeros(N),theta);
    t=tic; A=system_matrix(N,theta,xp); build=toc(t);
    x=rand(N^2,1); t=tic; for i=1:10, y=A*x; end; fwd=toc(t)/10;
    t=tic; for i=1:10, z=A'*y; end; back=toc(t)/10; %#ok<NASGU>
    m=whos('A');
    C(k,:)=[views(k) size(A,1) nnz(A)/numel(A)*100 m.bytes/2^20 build fwd+back];
end
C=array2table(C,'VariableNames',{'Views','Measurements','NonzeroPercent','MemoryMB','BuildSeconds','ForwardPlusBackSeconds'});
disp(C);
writetable(T,fullfile(root,'results','tables','system_matrix_accuracy.csv'));
writetable(C,fullfile(root,'results','tables','system_matrix_cost.csv'));

n=33; [~,xp]=radon(zeros(n),30); A=system_matrix(n,30,xp);
beam=reshape(full(A(find(xp==4),:)),n,n);
fig=figure('Visible','off','Color','w','Position',[50 50 1600 400]);
try, theme(fig,'light'); catch, end
t=tiledlayout(fig,1,4,'TileSpacing','compact','Padding','compact');
nexttile(t); imagesc(beam); axis image; colorbar;
title({'One row of A as an image','beam at 30 degrees, 33 x 33 grid'});
panels={r.P,r.exact,abs(r.P-r.exact)}; names={'Our matrix: A x','Exact (Module A)','Absolute difference'};
for k=1:3
    nexttile(t); imagesc(r.S.theta,r.S.s_mm,panels{k}); axis xy; colorbar; title(names{k});
    xlabel('View angle (degrees)'); ylabel('Detector position (mm)');
    if k<3, clim([0 max(r.exact(:))]); end
end
colormap(fig,gray);
title(t,sprintf('System matrix check, N = 257: %.2f%% error (student project, not for diagnosis)',100*T.GlobalError(3)));
exportgraphics(fig,fullfile(root,'results','figures','system_matrix.png'),'Resolution',150); close(fig);
end
