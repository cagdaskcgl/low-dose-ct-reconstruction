function [runs,noPhoton]=run_sweep(mu,G,mask,firstSeed)
% 4 view counts x 4 doses on one image, all ten methods of sweep_methods.
%   mu    reference in mm^-1
%   G     its Module A sinogram structure: 180 views, no noise
%   mask  object region for the inside metrics
% Views and doses are those of variantsA in ModuleA/run_module_A.m. Noisy
% conditions have 10 realisations, seeds firstSeed+1000*v+100*d+k.
% noPhoton: share of detector readings without a single photon.
views=[180 90 45 30]; doses=[Inf 1e5 1e4 1e3]; realisations=10;
assert(numel(G.theta)==180 && isinf(G.I0),'G must have 180 noiseless views.');
rows={}; z={}; started=tic;
for v=1:numel(views)
    pick=1:180/views(v):180;
    base=G; base.theta=G.theta(pick); base.clean=G.clean(:,pick);
    A=system_matrix(base.N,base.theta,base.xp);
    for d=1:numel(doses)
        n=realisations; if isinf(doses(d)), n=1; end
        f=zeros(n,1);
        for k=1:n
            seed=firstSeed+1000*v+100*d+k;
            S=doseA(base,doses(d),seed); f(k)=S.zeroFraction;
            R=sweep_methods(mu,S,A,mask);
            id=repmat(table(views(v),doses(d),seed,'VariableNames',{'Views','I0','Seed'}),height(R),1);
            rows{end+1,1}=[id R]; %#ok<AGROW>
        end
        z(end+1,:)={views(v),doses(d),mean(f)}; %#ok<AGROW>
        fprintf('%d views, I0 = %g done (%.0f s)\n',views(v),doses(d),toc(started));
    end
end
runs=vertcat(rows{:});
noPhoton=cell2table(z,'VariableNames',{'Views','I0','ZeroFraction_mean'});
end
