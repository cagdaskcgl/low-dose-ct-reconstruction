function test_sirt_settings
% The frozen settings must follow from the saved study and the written rule.
root=fileparts(fileparts(mfilename('fullpath')));
T=readtable(fullfile(root,'results','tables','iteration_study.csv'),'TextType','string');
choice=select_sirt_settings(T); [lambda,iterations]=sirt_settings;
assert(choice.Lambda==lambda && choice.Iteration==iterations,'Frozen settings do not match the study');

% Only noisy radon rows may influence the choice.
other=T; ignored=other.Source=="exact" | isinf(other.I0);
other.PSNR_mean(ignored)=0;
again=select_sirt_settings(other);
assert(isequal(again(:,{'Lambda','Iteration'}),choice(:,{'Lambda','Iteration'})));

% Phantom without noise: the residual falls all the way (C5).
for v=[45 180]
    for m=unique(T.Lambda)'
        s=T(T.Source=="radon"&T.Views==v&isinf(T.I0)&T.Lambda==m,:);
        assert(issorted(s.Iteration) && all(diff(s.RelativeResidual)<0));
    end
end

% One saved value is reproduced from scratch.
addpath(fullfile(root,'..','ModuleA'));          % path is restored by run_tests
[G,mu]=gateA(257); p=1:4:180; G.theta=G.theta(p); G.clean=G.clean(:,p);
psnr=zeros(1,3);
for k=1:3
    q=evaluate_pair(mu,reconstruct_sirt(doseA(G,1e3,50400+k),iterations,lambda)); psnr(k)=q.PSNR_dB;
end
s=T(T.Source=="radon"&T.Views==45&T.I0==1e3&T.Lambda==lambda&T.Iteration==iterations,:);
assert(abs(mean(psnr)-s.PSNR_mean)<1e-6,'Saved PSNR not reproduced');
fprintf('Frozen SIRT settings verified: lambda = %g, %d iterations.\n',lambda,iterations);
end
