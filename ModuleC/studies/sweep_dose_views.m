function [runs,summary,gains]=sweep_dose_views(folder)
% Week 12 sweep: 4 view counts x 4 doses on the phantom, SIRT against FBP.
%
% Views 180, 90, 45, 30 and doses Inf, 1e5, 1e4, 1e3, as in variantsA of
% ModuleA/run_module_A.m. N = 257, Module A radon sinograms.
% In every run all ten methods see the same sinogram:
%   four FBP filters (Module B code), the same four with negative pixels set
%   to zero afterwards, and SIRT with and without the non-negativity rule.
% SIRT uses the frozen settings. Noisy conditions have 10 realisations with
% their own seeds, 61101 to 64410; study_iterations used 50201 to 50403.
%
% Writes sweep_runs.csv, sweep_summary.csv and sweep_gains.csv into folder.
% Without an argument: results/tables, and the summary figure is drawn too.
root=fileparts(fileparts(mfilename('fullpath')));
draw=nargin<1; if draw, folder=fullfile(root,'results','tables'); end
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'studies'),fullfile(root,'..','ModuleA'), ...
    fullfile(root,'..','ModuleB','core'));
views=[180 90 45 30]; doses=[Inf 1e5 1e4 1e3]; realisations=10;

[G,mu]=gateA(257); rows={}; started=tic;
for v=1:numel(views)
    pick=1:180/views(v):180;
    base=G; base.theta=G.theta(pick); base.clean=G.clean(:,pick);
    A=system_matrix(base.N,base.theta,base.xp);
    for d=1:numel(doses)
        n=realisations; if isinf(doses(d)), n=1; end
        for k=1:n
            seed=60000+1000*v+100*d+k;
            R=sweep_methods(mu,doseA(base,doses(d),seed),A);
            id=repmat(table(views(v),doses(d),seed,'VariableNames',{'Views','I0','Seed'}),height(R),1);
            rows{end+1,1}=[id R]; %#ok<AGROW>
        end
        fprintf('%d views, I0 = %g done (%.0f s)\n',views(v),doses(d),toc(started));
    end
end
runs=vertcat(rows{:});
[summary,gains]=summarise_sweep(runs);
writetable(runs,fullfile(folder,'sweep_runs.csv'));
writetable(summary,fullfile(folder,'sweep_summary.csv'));
writetable(gains,fullfile(folder,'sweep_gains.csv'));
if draw, plot_sweep(gains); end
end
