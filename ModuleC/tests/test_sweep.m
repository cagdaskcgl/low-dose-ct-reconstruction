function test_sweep
% The saved sweep is complete, fair and reproducible from its seeds.
root=fileparts(fileparts(mfilename('fullpath'))); tables=fullfile(root,'results','tables');
runs=readtable(fullfile(tables,'sweep_runs.csv'),'TextType','string');
saved=readtable(fullfile(tables,'sweep_gains.csv'),'TextType','string');
assert(isequal(unique(runs.Views)',[30 45 90 180]) && isequal(unique(runs.I0)',[1e3 1e4 1e5 Inf]));
assert(height(runs)==4*(1+3*10)*10,'Runs are missing.');

% Noise seeds: all different, none shared with study_iterations.
noisy=unique(runs(isfinite(runs.I0),{'Views','I0','Seed'}));
used=reshape(50000+100*(1:4)+(1:3)',1,[]);
assert(numel(unique(noisy.Seed))==120 && ~any(ismember(noisy.Seed,used)));

% The saved gains follow from the single runs.
[~,gains]=summarise_sweep(runs);
assert(isequal(gains.BestFBP,saved.BestFBP) && isequal(gains.SeedsWon,saved.SeedsWon));
assert(max(abs(gains.Gain_mean-saved.Gain_mean))<1e-9);

% The gain is measured against the best of the four filters.
for k=1:height(saved)
    here=runs(runs.Views==saved.Views(k)&runs.I0==saved.I0(k),:);
    for f=["ram-lak","shepp-logan","cosine","hann"]
        assert(mean(here.(saved.Metric(k))(here.Method=="FBP "+f))<=saved.BestFBP_mean(k)+1e-9);
    end
end

% One noisy run is reproduced from scratch, all ten methods.
addpath(fullfile(root,'..','ModuleA'),fullfile(root,'..','ModuleB','core'));   % run_tests restores the path
[G,mu]=gateA(257); p=1:6:180; G.theta=G.theta(p); G.clean=G.clean(:,p);
s=runs(runs.Views==30&runs.I0==1e3,:); s=s(s.Seed==s.Seed(1),:);
R=sweep_methods(mu,doseA(G,1e3,s.Seed(1)),system_matrix(G.N,G.theta,G.xp),object_mask(mu));
assert(isequal(R.Method,s.Method) && max(abs(R{:,2:5}-s{:,{'PSNR','SSIM','PSNR_inside','SSIM_inside'}}),[],'all')<1e-6);
disp('Sweep checks passed: 16 conditions, 120 noise seeds.');
end
