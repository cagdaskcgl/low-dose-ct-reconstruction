function [runs,summary,gains]=sweep_dose_views(folder)
% Week 12 sweep: 4 view counts x 4 doses on the phantom, SIRT against FBP.
%
% Views 180, 90, 45, 30 and doses Inf, 1e5, 1e4, 1e3, as in variantsA of
% ModuleA/run_module_A.m. N = 257, Module A radon sinograms.
% In every run all ten methods see the same sinogram:
%   four FBP filters (Module B code), the same four with negative pixels set
%   to zero afterwards, and SIRT with and without the non-negativity rule.
% SIRT uses the frozen settings. Noisy conditions have 10 realisations with
% their own seeds, 61201 to 64410; study_iterations used 50201 to 50403.
% Every metric is given for the whole image and inside the object
% (reference above 0, holes filled), because half of the image is empty.
%
% Writes sweep_runs.csv, sweep_summary.csv and sweep_gains.csv into folder.
% Without an argument: results/tables, and the two figures are drawn too.
root=fileparts(fileparts(mfilename('fullpath')));
draw=nargin<1; if draw, folder=fullfile(root,'results','tables'); end
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'studies'),fullfile(root,'..','ModuleA'), ...
    fullfile(root,'..','ModuleB','core'));
[G,mu]=gateA(257); mask=object_mask(mu);
fprintf('Object covers %.1f%% of the phantom image\n',100*mean(mask(:)));
runs=run_sweep(mu,G,mask,60000);
[summary,gains]=summarise_sweep(runs);
writetable(runs,fullfile(folder,'sweep_runs.csv'));
writetable(summary,fullfile(folder,'sweep_summary.csv'));
writetable(gains,fullfile(folder,'sweep_gains.csv'));
if draw, plot_sweep(gains,'phantom'); end
end
