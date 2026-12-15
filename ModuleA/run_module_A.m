function out = run_module_A(mode)
% Run from the ModuleA folder. Each run creates a separate output folder.
% 'phantom' works with no dataset. 'full' requires the 30 files in manifest.csv.
if nargin<1, mode='full'; end
mode=validatestring(mode,{'phantom','full'});
root=fileparts(mfilename('fullpath'));
if strcmp(mode,'full')
    fid=fopen(fullfile(root,'manifest.csv'),'r');
    assert(fid>=0,'Missing manifest.csv'); fgetl(fid);
    list=textscan(fid,'%s%s%s%s%f%f%f','Delimiter',','); fclose(fid);
    for k=1:numel(list{1})
        name=fullfile(root,'data',list{1}{k});
        assert(exist(name,'file')==2,'Missing %s. See data/README.md or run demo_AB.',name);
    end
end
base=fullfile(root,['run_' datestr(now,'yyyymmdd_HHMMSS')]);
out=base; n=0;
while exist(out,'dir'), n=n+1; out=sprintf('%s_%d',base,n); end
mkdir(out); fprintf('Output folder %s\n',out);
testA;
fid=fopen(fullfile(out,'environment.txt'),'w');
fprintf(fid,'Runtime %s\n',version);
if exist('OCTAVE_VERSION','builtin')
    fprintf(fid,'GNU Octave compatibility run\n');
else
    fprintf(fid,'MATLAB\n');
end
fprintf(fid,'Unit tests passed\n'); fclose(fid);
G=zeros(3,5); sizes=[129 257 513];
for k=1:3
    [S,mu,A,G(k,:)]=gateA(sizes(k));
    if k==2
        imwrite(mu/0.02,fullfile(out,'phantom.png'));
        imwrite(S.clean/2,fullfile(out,'numeric.png'));
        imwrite(max(A,0)/2,fullfile(out,'analytic.png'));
        imwrite(min(1,abs(S.clean-A)/0.1),fullfile(out,'error.png'));
        save(fullfile(out,'gate.mat'),'S','mu','A','-v7');
        variantsA(S,out,'phantom');
    end
end
writeCsvA(out,'gate.csv','N,relative_L2,worst_angle_L2,RMSE,max_abs',G);
disp(G);
assert(G(2,2)<0.05 && G(2,3)<0.08 && G(3,2)<G(2,2),'Review geometry and scaling');
if strcmp(mode,'phantom')
    disp('PASS - phantom validation and 16 variants completed');
    return
end
f=fopen(fullfile(root,'manifest.csv'),'r'); fgetl(f);
C=textscan(f,'%s%s%s%s%f%f%f','Delimiter',','); fclose(f);
assert(numel(unique(C{1}))==30);
uids=cell(30,1); stats=zeros(30,5);
for i=1:30
    [m,dx,hu,d]=readCT_A(fullfile(root,'data',C{1}{i}));
    assert(strcmp(d.SeriesInstanceUID,C{3}{i}) && abs(d.ImagePositionPatient(3)-C{5}(i))<1e-4);
    uids{i}=d.SOPInstanceUID;
    % Mean of each 2x2 block preserves field of view.
    mu=(m(1:2:end,1:2:end)+m(2:2:end,1:2:end)+m(1:2:end,2:2:end)+m(2:2:end,2:2:end))/4;
    S=forwardA(mu,2*dx,180,Inf,495+i);
    assert(all(isfinite(S.p(:))) && max(S.p(:))>0);
    stats(i,:)=[i dx d.SliceThickness min(S.p(:)) max(S.p(:))];
    save(fullfile(out,sprintf('CT_%02d.mat',i)),'S','mu','-v7');
    if i==1
        imwrite(min(1,max(0,(hu+1000)/1500)),fullfile(out,'slice.png'));
        imwrite(min(1,S.clean/10),fullfile(out,'real_sino.png'));
        variantsA(S,out,'CT01');
    end
    fprintf('CT %d/30\n',i);
end
assert(numel(unique(uids))==30);
writeCsvA(out,'CT.csv','manifest_row,original_dx_mm,thickness_mm,min_p,max_p',stats);
disp('PASS - all checks and 30 projections completed');
if ~exist('OCTAVE_VERSION','builtin')
    figure('Name','Module A | Student project - not for diagnosis');
    files={'slice','real_sino','phantom','numeric','analytic','error'};
    for k=1:6
        subplot(2,3,k); imshow(imread(fullfile(out,[files{k} '.png'])));
        title(strrep(files{k},'_',' '));
    end
end
end

function variantsA(base,out,label)
views=[180 90 45 30]; budgets=[Inf 1e5 1e4 1e3];
R=zeros(16,6); k=0;
for v=views
    S=base; idx=1:(180/v):180;
    S.theta=base.theta(idx); S.clean=base.clean(:,idx);
    for I0=budgets
        k=k+1; S=doseA(S,I0,base.seed+100*k);
        R(k,:)=[v I0 S.seed S.zeroFraction sqrt(mean((S.p(:)-S.clean(:)).^2)) max(S.p(:))];
        save(fullfile(out,sprintf('%s_v%d_I%g.mat',label,v,I0)),'S','-v7');
    end
end
writeCsvA(out,[label '_variants.csv'],'views,I0,seed,zero_fraction,RMSE_p,max_p',R);
end

function writeCsvA(out,name,header,X)
f=fopen(fullfile(out,name),'w'); fprintf(f,'%s\n',header);
fmt=[repmat('%.12g,',1,size(X,2)-1) '%.12g\n'];
fprintf(f,fmt,X'); fclose(f);
end
