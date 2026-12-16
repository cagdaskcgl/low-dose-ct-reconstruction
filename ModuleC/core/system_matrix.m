function A=system_matrix(N,theta,xp)
% Parallel-beam system matrix for an N x N image. A*x(:) is the sinogram.
%
%   theta  view angles in degrees
%   xp     detector bin centres in pixels, spacing 1 (S.xp from Module A)
%
% Row i is one measurement (detector bin, view). Column j is one pixel.
% A(i,j) is the area that pixel j shares with the one-pixel-wide beam i,
% so it is the mean path length of the beam in that pixel, in pixels.
% Multiply by the pixel size dx (mm) to get physical line integrals:
%   p = dx * A * mu(:)
% Rows follow S.p(:): all bins of view 1, then all bins of view 2, ...
%
% Pixel centres and angle direction follow MATLAB radon, so Module A
% sinograms can be used directly. The weights are our own and do not use
% radon.
validateattributes(N,{'numeric'},{'scalar','integer','positive'});
validateattributes(theta,{'numeric'},{'vector','real','finite','nonempty'});
validateattributes(xp,{'numeric'},{'vector','real','finite','nonempty'});
xp=double(xp(:)); theta=double(theta(:)'); numBins=numel(xp); numViews=numel(theta);
assert(all(abs(diff(xp)-1)<1e-9),'Detector spacing must be 1 pixel.');

% Pixel centres: x to the right, y upwards, origin at the radon centre pixel.
c=floor((N+1)/2);
[col,row]=meshgrid(1:N,1:N);
x=col(:)-c; y=c-row(:);

I=cell(1,numViews); J=I; W=I;
for v=1:numViews
    s=x*cosd(theta(v))+y*sind(theta(v));      % where each pixel centre lands
    middle=round(s-xp(1))+1;                  % nearest detector bin
    bins=middle+(-1:1);                       % a pixel reaches at most 3 bins
    d=xp(1)+bins-1-s;                         % bin centre minus pixel centre
    w=covered(d+0.5,theta(v))-covered(d-0.5,theta(v));
    keep=w>1e-12 & bins>=1 & bins<=numBins;
    pixels=repmat((1:N^2)',1,3);
    I{v}=bins(keep)+(v-1)*numBins; J{v}=pixels(keep); W{v}=w(keep);
end
A=sparse(vertcat(I{:}),vertcat(J{:}),vertcat(W{:}),numBins*numViews,N^2);
end

function F=covered(u,angle)
% Area of a unit pixel lying below offset u, measured along the detector.
% The shadow of a square is a trapezoid; this is its running integral.
a=abs(cosd(angle)); b=abs(sind(angle));
if min(a,b)<1e-6                              % shadow is a plain box
    F=min(max(u+0.5,0),1); return
end
g=@(t) max(t,0).^2/2;
F=(g(u+(a+b)/2)-g(u+(a-b)/2)-g(u-(a-b)/2)+g(u-(a+b)/2))/(a*b);
F=min(max(F,0),1);
end
