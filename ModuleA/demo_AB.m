function [R,out] = demo_AB(showPlot)
% Run from ModuleA. No DICOM download needed.
if nargin<1, showPlot=true; end
root=fileparts(mfilename('fullpath'));
old=path; guard=onCleanup(@()path(old));
addpath(fullfile(root,'integration'));
out=run_module_A('phantom');
R=run_A_to_B(out,'phantom_v180_I10000.mat',showPlot);
assert(isequal(size(R.images),[257 257 4]) && all(isfinite(R.rmse)));
disp('PASS - Module A to B phantom demo');
end
