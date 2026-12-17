function check_sweep_repeats
% Requirement C7: run the whole sweep again and compare it with the saved
% tables. The files must be identical byte for byte.
root=fileparts(fileparts(mfilename('fullpath')));
again=tempname; mkdir(again); guard=onCleanup(@() rmdir(again,'s')); %#ok<NASGU>
sweep_dose_views(again);
for name=["sweep_runs.csv","sweep_summary.csv","sweep_gains.csv"]
    same=isequal(fileread(fullfile(root,'results','tables',name)),fileread(fullfile(again,name)));
    assert(same,'%s differs between the two runs.',name);
    fprintf('%s: identical in both runs\n',name);
end
disp('C7 passed: the sweep repeats exactly.');
end
