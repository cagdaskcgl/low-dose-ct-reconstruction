function [S,mu,A,metrics]=gateA(N)
% Odd N aligns the phantom origin with the central detector.
assert(N>1 && mod(N,2)==1);
[F,E]=phantom('Modified Shepp-Logan',N);
mu=0.02*max(F,0); radius=128;
S=forwardA(mu,2*radius/(N-1),180,Inf,495);
A=analyticA(E,S.s_mm,S.theta,radius,0.02);
D=S.clean-A;
rel=norm(D,'fro')/norm(A,'fro');
byAngle=sqrt(sum(D.^2,1)./sum(A.^2,1));
metrics=[N rel max(byAngle) sqrt(mean(D(:).^2)) max(abs(D(:)))];
end
