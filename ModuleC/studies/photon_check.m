function T=photon_check
% How many photons reach the detector in the phantom and in the CT slice?
% Expected count of a ray is I0*exp(-p), with p the noiseless line integral
% (180 views). No noise is drawn and nothing is reconstructed.
%   object rays     rays that cross the object mask; the others pass air
%   NoiseRMS        root mean square of 1/sqrt(count) over the object rays,
%                   the first-order standard deviation of the noisy p
root=fileparts(fileparts(mfilename('fullpath')));
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'..','ModuleA'));
I0=1e3; rows={};
for name=["phantom","CT"]
    if name=="phantom"
        [S,mu]=gateA(257); mask=object_mask(mu);
    else
        [mu,dx,mask]=read_ct_reference;
        assert(~isempty(mu),'The DICOM slice is missing. Put it into ModuleC/data.');
        S=forwardA(mu,dx,180,Inf,495);
    end
    through=radon(double(mask),S.theta)>0;
    n=I0*exp(-S.clean); p=S.clean(through); m=n(through);
    rows(end+1,:)={name,S.dx,nnz(through)/numel(through),max(S.clean(:)),median(p), ...
        min(n(:)),median(n(:)),median(m),mean(m<10),sqrt(mean(1./m))}; %#ok<AGROW>
end
T=cell2table(rows,'VariableNames',{'Image','dx_mm','ObjectRayShare','MaxLineIntegral', ...
    'MedianLineIntegral_object','MinCount','MedianCount_all','MedianCount_object', ...
    'ShareBelow10_object','NoiseRMS_object'});
writetable(T,fullfile(root,'results','tables','photon_check.csv'));
end
