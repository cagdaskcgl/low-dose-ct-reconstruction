function test_sweep_ct
% The saved CT sweep is complete and uses its own seeds. If the DICOM slice
% is present (it is not in the repository), one run is reproduced.
root=fileparts(fileparts(mfilename('fullpath'))); tables=fullfile(root,'results','tables');
read=@(f) readtable(fullfile(tables,f),'TextType','string');
runs=read('sweep_ct_runs.csv'); saved=read('sweep_ct_gains.csv'); phantom=read('sweep_runs.csv');
assert(height(runs)==4*(1+3*10)*10,'Runs are missing.');
seeds=unique(runs.Seed(isfinite(runs.I0)));
used=[reshape(50000+100*(1:4)+(1:3)',1,[]) unique(phantom.Seed)'];
assert(numel(seeds)==120 && ~any(ismember(seeds,used)));
[~,gains]=summarise_sweep(runs);
assert(isequal(gains.BestFBP,saved.BestFBP) && max(abs(gains.Gain_mean-saved.Gain_mean))<1e-9);
addpath(fullfile(root,'..','ModuleA'),fullfile(root,'..','ModuleB','core'));   % run_tests restores the path
[mu,dx,mask]=read_ct_reference;
if isempty(mu), disp('CT tables checked. DICOM slice not present, reproduction SKIPPED.'); return; end
assert(isequal(size(mu),[256 256]) && abs(mean(mask(:))-0.438)<0.001);
G=forwardA(mu,dx,180,Inf,495); p=1:6:180; G.theta=G.theta(p); G.clean=G.clean(:,p);
s=runs(runs.Seed==74401,:); m={'PSNR','SSIM','PSNR_inside','SSIM_inside'};
R=sweep_methods(mu,doseA(G,1e3,74401),system_matrix(G.N,G.theta,G.xp),mask);
assert(isequal(R.Method,s.Method) && max(abs(R{:,m}-s{:,m}),[],'all')<1e-6);
disp('CT sweep checks passed, one run reproduced from the DICOM slice.');
end
