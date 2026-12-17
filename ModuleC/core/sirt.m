function [x,info]=sirt(A,b,iterations,lambda,options)
% Simultaneous iterative reconstruction technique (SIRT) for A*x = b.
%
% Each iteration does four things:
%   1. project the current image            A*x
%   2. compare with the measurement         r = b - A*x
%   3. share each beam's error over its path     R*r, R = 1/(row sums of A)
%   4. spread it back and average per pixel      C*A'*(R*r), C = 1/(column sums)
% The correction is multiplied by the relaxation factor lambda and added.
%
%   iterations  number of iterations, integer >= 1
%   lambda      relaxation factor, 0 < lambda < 2 (convergence range)
%   options.start        first image, default zero
%   options.nonnegative  set negative pixels to zero each time, default true
%   options.keep         iterations whose image is saved, default none
%
% info.residual(k)  norm(b-A*x)/norm(b) after iteration k
% info.weighted(k)  the same with weights R; this is what SIRT minimises
% info.images       saved images, one column per entry of options.keep
%
% The solver never sees the reference image.
arguments
    A double
    b (:,1) double {mustBeFinite}
    iterations (1,1) double {mustBeInteger,mustBePositive}
    lambda (1,1) double {mustBePositive,mustBeLessThan(lambda,2)} = 1
    options.start (:,1) double {mustBeFinite} = zeros(size(A,2),1)
    options.nonnegative (1,1) logical = true
    options.keep (1,:) double {mustBeInteger,mustBePositive} = []
end
assert(numel(b)==size(A,1),'b needs one value per row of A.');
assert(numel(options.start)==size(A,2),'start needs one value per column of A.');
assert(all(options.keep<=iterations),'keep contains an iteration that is never reached.');

rowSum=full(sum(A,2)); colSum=full(sum(A,1))';
R=zeros(size(rowSum)); R(rowSum>0)=1./rowSum(rowSum>0);   % beams that miss the image get 0
C=zeros(size(colSum)); C(colSum>0)=1./colSum(colSum>0);

x=options.start;
info.residual=zeros(iterations,1); info.weighted=zeros(iterations,1);
info.images=zeros(numel(x),numel(options.keep));
scale=norm(b); scaleR=sqrt(sum(R.*b.^2));
if scale==0, scale=1; end
if scaleR==0, scaleR=1; end
r=b-A*x;
for k=1:iterations
    x=x+lambda*(C.*(A'*(R.*r)));
    if options.nonnegative, x=max(x,0); end
    r=b-A*x;
    info.residual(k)=norm(r)/scale;
    info.weighted(k)=sqrt(sum(R.*r.^2))/scaleR;
    info.images(:,options.keep==k)=repmat(x,1,nnz(options.keep==k));
end
info.keep=options.keep; info.lambda=lambda;
end
