function testA
E=[1 1 1 0 0 0];
assert(norm(analyticA(E,[-2;0;2],0,2,1)-[0;4;0])<1e-12);
M=zeros(65); M(23,38)=1;
S=forwardA(M,0.5,180,Inf,1);
assert(isequal(S.p,S.clean) && S.theta(end)==179);
c=S.xp'*S.p./sum(S.p,1);
assert(max(abs(c([1 91])-[5 10]))<1e-6);
T=forwardA(M,0.5,45,Inf,1);
assert(norm(T.p-S.p(:,1:4:end),'fro')<1e-8);
assert(max(abs(sum(S.p,1)-0.5))<1e-8);
B.clean=zeros(400,400);
U=doseA(B,100,8); W=doseA(B,100,8);
assert(isequal(U.counts,W.counts));
assert(abs(mean(U.counts(:))-100)<0.2 && abs(var(U.counts(:))-100)<2);
B.clean=1000; Z=doseA(B,10,1);
assert(Z.zeroFraction==1 && isfinite(Z.p));
failed=false;
try
    forwardA(M,1,0,Inf,1);
catch
    failed=true;
end
assert(failed,'Invalid view count accepted');
disp('Module A unit tests passed');
end
