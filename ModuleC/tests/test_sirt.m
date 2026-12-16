function test_sirt
% By hand: columns sum to 12 15 18, rows to 6 15 24. Starting from zero,
% every pixel first gets the average of its two beams, e.g. (12/3+6/3)/2 = 3.
X=[1 2 3;4 5 6;7 8 9];
A=system_matrix(3,[0 90],(-1:1)'); b=A*X(:);
first=reshape(sirt(A,b,1,1),3,3);
assert(norm(first-[3 3.5 4;4.5 5 5.5;6 6.5 7],'fro')<1e-12);
second=reshape(sirt(A,b,2,1),3,3);
assert(norm((second-X)-(first-X)/2,'fro')<1e-12,'Error must halve in this example');

% C4: unique solution, noiseless data. Random pixels are the hardest image.
[A,b,X]=randomProblem(8,16);
x=sirt(A,b,20000,1.9);
err=norm(x-X(:))/norm(X(:)); assert(err<0.01,'C4 failed: %.3g',err);
fprintf('C4 passed: relative image error %.3f%% on an 8 x 8 problem.\n',100*err);

% Larger problem: fine detail converges slowly, so do not ask for the exact
% image. Ask for the image that theory predicts after 2000 iterations.
[A,b,X]=randomProblem(16,32); N=16;
B=full(A); r=sum(B,2); r(r>0)=1./r(r>0); d=sqrt(1./sum(B,1)');
M=(d*d').*(B'*(r.*B)); [Q,E]=eig((M+M')/2); e=diag(E);
theory=X(:)-d.*(Q*((1-1.9*e).^2000.*(Q'*(X(:)./d))));
x=sirt(A,b,2000,1.9,'nonnegative',false);
assert(norm(x-theory)<1e-10*norm(theory),'SIRT differs from theory');
% The largest eigenvalue is 1, which is why lambda must stay below 2.
assert(abs(max(e)-1)<1e-9 && min(e)>0);

% C5: weighted residual never increases, with and without clipping.
for lambda=[0.1 0.5 1 1.5 1.99]
    for clip=[true false]
        [~,info]=sirt(A,b,300,lambda,'nonnegative',clip);
        assert(all(diff(info.weighted)<=1e-12),'Residual increased at lambda %.2f',lambda);
    end
end
% C6: invalid settings are rejected; saved images match separate runs.
for bad={{0,1},{1.5,1},{10,0},{10,2},{10,-1},{10,NaN}}
    failed=false;
    try, sirt(A,b,bad{1}{:}); catch, failed=true; end
    assert(failed,'Invalid setting accepted');
end
[x,info]=sirt(A,b,10,1,'keep',[3 10]);
assert(isequal(info.images,[sirt(A,b,3,1) x]));
% Zero data gives a zero image; noisy data never gives negative pixels.
assert(~any(sirt(A,zeros(size(b)),5,1)));
assert(all(sirt(A,b+randn(size(b)),50,1)>=0));

% The wrapper handles the pixel size: same image for a different dx.
[~,~,~,theta,xp]=randomProblem(16,32); mu=0.02*X; p=reshape(A*mu(:),numel(xp),[]);
S=struct('N',N,'theta',theta,'xp',xp);
S.dx=1.3; S.p=1.3*p; m1=reconstruct_sirt(S,50); S.dx=1; S.p=p; m2=reconstruct_sirt(S,50,1,A);
assert(norm(m1-m2,'fro')<1e-12);
fprintf('SIRT checks passed.\n');
end

function [A,b,X,theta,xp]=randomProblem(N,views)
theta=(0:views-1)*180/views; [~,xp]=radon(zeros(N),theta);
A=system_matrix(N,theta,xp); assert(rank(full(A))==N^2,'Solution not unique');
old=rng(495,'twister'); guard=onCleanup(@() rng(old)); X=rand(N); b=A*X(:);
end
