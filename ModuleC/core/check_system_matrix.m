function [T,last]=check_system_matrix(sizes)
% Relative error of A*x against the exact ellipse sinogram of Module A,
% which uses neither A nor radon. radon is listed for comparison.
moduleA=fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))),'ModuleA');
assert(isfolder(moduleA),'ModuleA not found');
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(moduleA);
rows=zeros(numel(sizes),5);
for k=1:numel(sizes)
    N=sizes(k);
    [S,mu,exact]=gateA(N);
    P=S.dx*reshape(system_matrix(N,S.theta,S.xp)*mu(:),size(exact));
    D=P-exact;
    rows(k,:)=[N norm(D,'fro')/norm(exact,'fro') ...
        max(sqrt(sum(D.^2,1)./sum(exact.^2,1))) ...
        norm(S.clean-exact,'fro')/norm(exact,'fro') norm(P-S.clean,'fro')/norm(S.clean,'fro')];
end
T=array2table(rows,'VariableNames',{'N','GlobalError','WorstViewError','RadonGlobalError','DifferenceFromRadon'});
last=struct('S',S,'mu',mu,'exact',exact,'P',P);
end
