function mask=object_mask(mu,threshold)
% Object region of a reference image: pixels above threshold, largest
% connected piece, holes filled.
%   phantom  threshold 0
%   CT       threshold 0.01 mm^-1, which is -500 HU with water = 0.02
if nargin<2, threshold=0; end
mask=imfill(bwareafilt(mu>threshold,1),'holes');
end
