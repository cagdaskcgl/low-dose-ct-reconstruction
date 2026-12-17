function test_metrics_match_moduleB
% On images in [0,1], Modules B and C must report the same numbers.
core=fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))),'ModuleB','core');
assert(isfolder(core),'ModuleB/core not found');
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(core);
P=generate_phantom(256,'Modified Shepp-Logan');
[sino,~,info]=simulate_lowdose_sinogram(P,90,1e4,0.02,495);
X=reconstruct_fbp_custom(sino,info.theta,'hann',1,256);
[s,b]=phantom_rois(256);
c=evaluate_pair(P,X,s,b); m=compute_image_metrics(X,P);
assert(max(abs([c.PSNR_dB-m.PSNR, c.SSIM-m.SSIM, c.CNR-m.CNR]))<1e-9);
fprintf('Module B and C metrics agree (%.2f dB, SSIM %.3f, CNR %.2f).\n',c.PSNR_dB,c.SSIM,c.CNR);
end
