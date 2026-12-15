function S=doseA(S,I0,seed)
% Resample from clean line integrals. Restore the caller's random state.
validateattributes(I0,{'numeric'},{'scalar','positive','real','nonnan'});
validateattributes(seed,{'numeric'},{'scalar','integer','nonnegative','<=',2^32-1});
S.I0=I0; S.seed=seed; S.counts=[]; S.zeroFraction=0;
if isinf(I0)
    S.p=S.clean; return
end
lambda=I0*exp(-S.clean);
if exist('OCTAVE_VERSION','builtin')
    old=randp('state'); guard=onCleanup(@()randp('state',old));
    randp('state',seed); S.counts=randp(lambda);
else
    old=rng; guard=onCleanup(@()rng(old));
    rng(seed,'twister'); S.counts=poissrnd(lambda);
end
S.zeroFraction=nnz(S.counts==0)/numel(S.counts);
S.p=-log(max(0.5,S.counts)/I0);
end
