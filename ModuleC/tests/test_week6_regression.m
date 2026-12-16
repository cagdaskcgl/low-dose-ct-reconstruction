function test_week6_regression
% Rerun the 24 Week 6 cases and compare with the table saved on 1 Nov 2026.
root=fileparts(fileparts(mfilename('fullpath')));
saved=readtable(fullfile(root,'results','week6','metrics.csv'),'TextType','string');
out=tempname; guard=onCleanup(@() rmdir(out,'s')); %#ok<NASGU>
[~,r]=evalc('run_week6_integration(out)');
assert(height(r)==24 && isequal(r.Views,saved.Views) && isequal(r.Filter,saved.Filter));
for name=["MSE","PSNR_dB","SSIM","CNR"]
    d=abs(r.(name)-saved.(name))./max(1,abs(saved.(name)));
    assert(max(d)<1e-9,'%s changed by %g',name,max(d));
end
fprintf('Week 6 regression passed (24 cases match the saved table).\n');
end
