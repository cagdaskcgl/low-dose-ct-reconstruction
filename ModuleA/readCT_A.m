function [mu,dx,HU,d]=readCT_A(file)
d=dicominfo(file);
assert(strcmp(d.Modality,'CT') && d.Rows==d.Columns,'Expected square CT');
sp=double(d.PixelSpacing);
assert(all(sp>0) && abs(sp(1)-sp(2))<1e-6,'Isotropic pixels required');
dx=sp(1);
raw=double(dicomread(file));
assert(ismatrix(raw),'Single frame CT required');
HU=raw*double(d.RescaleSlope)+double(d.RescaleIntercept);
if isfield(d,'PixelPaddingValue')
    HU(raw==double(d.PixelPaddingValue))=-1000;
end
mu=0.02*max(0,1+HU/1000);
end
