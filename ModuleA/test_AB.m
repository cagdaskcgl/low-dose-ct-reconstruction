function scores=test_AB(out)
% Validate all saved Module A measurements in one run. No input runs the demo.
if nargin<1, [~,out]=demo_AB(false); end
root=fileparts(mfilename('fullpath'));
old=path; guard=onCleanup(@()path(old)); addpath(fullfile(root,'integration'));
files=dir(fullfile(out,'*.mat'));
assert(any(strcmp({files.name},'gate.mat')),'Missing gate.mat');
fullRun=any(strcmp({files.name},'CT_01.mat'));
assert(numel(files)==17+46*fullRun,'Incomplete run or extra MAT files');
scores=zeros(numel(files),4);
for k=1:numel(files)
    R=run_A_to_B(out,files(k).name,false);
    scores(k,:)=R.rmse;
    if strcmp(files(k).name,'gate.mat')
        D=load(fullfile(out,'gate.mat'));
        ref=radon(D.mu,D.S.theta);
        assert(norm(ref-D.S.p/D.S.dx,'fro')<1e-10*norm(ref,'fro'),'Scaling mismatch');
        assert(R.rmse(1)<0.005,'Check phantom reconstruction scale or alignment');
    end
end
fprintf('PASS - %d inputs x 4 filters. RMSE columns: Ram-Lak, Shepp-Logan, Cosine, Hann.\n',numel(files));
end
