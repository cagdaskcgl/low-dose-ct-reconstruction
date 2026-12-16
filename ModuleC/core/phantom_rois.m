function [signalMask,backgroundMask]=phantom_rois(N)
% Fixed CNR regions on the N x N phantom, in coordinates from -1 to 1.
% Signal: disk at (0, 0.35), radius 0.05, reference value 0.3.
% Background: disk at (0.45, 0), radius 0.04, reference value 0.2.
% Same regions as the Module B defaults in compute_image_metrics.m.
[x,y]=meshgrid(linspace(-1,1,N),linspace(1,-1,N));
signalMask=x.^2+(y-0.35).^2 <= 0.05^2;
backgroundMask=(x-0.45).^2+y.^2 <= 0.04^2;
end
