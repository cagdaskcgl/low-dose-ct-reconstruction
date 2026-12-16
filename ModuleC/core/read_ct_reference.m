function [mu,dx,mask,info]=read_ct_reference(file)
% CT slice as a 256 x 256 reference in mm^-1, read the Module A way:
% readCT_A, then the mean of each 2 x 2 block and twice the pixel size.
% mask is the body: above -500 HU, largest piece, holes filled.
% Needs ModuleA on the path. The default slice is not in the repository;
% without it, all outputs are empty.
root=fileparts(fileparts(mfilename('fullpath')));
if nargin<1, file=fullfile(root,'data','818a63e8-9c8b-43f8-af68-5222f55f48c3.dcm'); end
mu=[]; dx=[]; mask=[]; info=[];
if ~isfile(file), return; end
[m,dx,~,info]=readCT_A(file); dx=2*dx;
mu=(m(1:2:end,1:2:end)+m(2:2:end,1:2:end)+m(1:2:end,2:2:end)+m(2:2:end,2:2:end))/4;
mask=object_mask(mu,0.01);                      % 0.01 mm^-1 = -500 HU
end
