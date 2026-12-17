function run_tests
% Run every tests/test_*.m file. Stops with an error at the first failure.
root=fileparts(mfilename('fullpath'));
oldPath=path; guard=onCleanup(@() path(oldPath)); %#ok<NASGU>
addpath(fullfile(root,'core'),fullfile(root,'tests'),fullfile(root,'week6'));
files=dir(fullfile(root,'tests','test_*.m'));
for k=1:numel(files)
    [~,name]=fileparts(files(k).name);
    fprintf('--- %s\n',name); feval(name);
end
fprintf('PASS: %d Module C test files\n',numel(files));
end
