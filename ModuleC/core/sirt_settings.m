function [lambda,iterations]=sirt_settings
% Frozen SIRT settings, chosen on the noisy phantom by study_iterations.
% Read from the saved table so that no number is copied by hand. Use these
% values unchanged in every dose/view sweep and on CT slices.
root=fileparts(fileparts(mfilename('fullpath')));
T=readtable(fullfile(root,'results','tables','sirt_settings.csv'));
lambda=T.Lambda; iterations=T.Iteration;
end
