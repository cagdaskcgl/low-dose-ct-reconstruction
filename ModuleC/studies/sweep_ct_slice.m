function [runs,summary,gains]=sweep_ct_slice
% The phantom sweep repeated on one real CT slice (LIDC-IDRI-0001).
%
% The slice is read as in Module A (read_ct_reference), 256 x 256. Views,
% doses, methods and frozen SIRT settings are those of sweep_dose_views;
% nothing was tuned on this slice. 10 new seeds per noisy condition, 71201
% to 74410. Metrics for the whole image and inside the body.
% Full scale in PSNR and SSIM is the largest reference value, here a metal
% clip at 3071 HU. ct_peak_check repeats one seed with a lower full scale.
%
% Writes results/tables/sweep_ct_*.csv and the figures sweep_ct_*.png.
root=fileparts(fileparts(mfilename('fullpath'))); tables=fullfile(root,'results','tables');
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'studies'),fullfile(root,'..','ModuleA'), ...
    fullfile(root,'..','ModuleB','core'));
[mu,dx,mask]=read_ct_reference;
assert(~isempty(mu),'The DICOM slice is missing. Put it into ModuleC/data (see README).');
G=forwardA(mu,dx,180,Inf,495);
fprintf('Body covers %.1f%% of the image, largest line integral %.2f\n',100*mean(mask(:)),max(G.p(:)));
[runs,noPhoton]=run_sweep(mu,G,mask,70000);
[summary,gains]=summarise_sweep(runs);
writetable(runs,fullfile(tables,'sweep_ct_runs.csv'));
writetable(summary,fullfile(tables,'sweep_ct_summary.csv'));
writetable(gains,fullfile(tables,'sweep_ct_gains.csv'));
writetable(noPhoton,fullfile(tables,'sweep_ct_no_photon.csv'));
plot_sweep(gains,'ct');
plot_ct_images;
end
