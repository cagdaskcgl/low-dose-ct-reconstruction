function [image,info]=reconstruct_sirt(S,iterations,lambda,A,varargin)
% SIRT image in mm^-1 from a Module A sinogram structure S.
% Pass A=system_matrix(S.N,S.theta,S.xp) to reuse it between calls, or [].
% Further name-value arguments go to sirt.
if nargin<3 || isempty(lambda), lambda=1; end
if nargin<4 || isempty(A), A=system_matrix(S.N,S.theta,S.xp); end
assert(isequal(size(A),[numel(S.p),S.N^2]),'A does not belong to this sinogram.');
[x,info]=sirt(A,S.p(:)/S.dx,iterations,lambda,varargin{:});
image=reshape(x,S.N,S.N);
end
