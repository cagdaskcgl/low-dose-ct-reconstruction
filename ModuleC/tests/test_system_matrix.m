function test_system_matrix
% Hand-checkable cases.
X=[1 2 3;4 5 6;7 8 9]; xp=(-3:3)';
A=system_matrix(3,[0 90],xp);
P=reshape(A*X(:),7,2);
assert(norm(P(:,1)-[0 0 12 15 18 0 0]')<1e-12,'0 degrees must give column sums');
assert(norm(P(:,2)-[0 0 24 15 6 0 0]')<1e-12,'90 degrees must give row sums, bottom row first');

% One pixel at 45 degrees. Its shadow is a triangle of half width sqrt(1/2).
w=full(system_matrix(1,45,xp)); side=(sqrt(0.5)-0.5)^2;
assert(norm(w-[0 0 side 1-2*side side 0 0]')<1e-12);

% Every pixel hands its full area to each view; no weight is negative.
N=64; theta=0:7:179; [~,xp]=radon(zeros(N),theta);
A=system_matrix(N,theta,xp);
assert(all(nonzeros(A)>0));
assert(max(abs(full(sum(A,1))-numel(theta)))<1e-9,'Area is lost or added');

% An off-centre pixel follows the sinusoid x*cos(theta)+y*sin(theta).
M=zeros(N); M(10,50)=1; c=floor((N+1)/2);
P=reshape(A*M(:),[],numel(theta));
centre=xp'*P./sum(P,1);
target=(50-c)*cosd(theta)+(c-10)*sind(theta);
assert(max(abs(centre-target))<0.05,'Pixel lands in the wrong place');  % bins are 1 pixel wide

% Independent check of the weights: cut the pixel into 800 x 800 pieces and
% count how many fall into each detector bin.
K=800; [u,v]=meshgrid(((1:K)-0.5)/K-0.5);
for k=2:numel(theta)
    s=target(k)+u(:)*cosd(theta(k))+v(:)*sind(theta(k));
    counted=histcounts(s,[xp-0.5;xp(end)+0.5])'/K^2;
    assert(max(abs(counted-P(:,k)))<1e-4,'Weight differs from the counted area');
end

% Any angle order and a single view work; a wrong detector is rejected.
B=system_matrix(N,theta(5),xp); r=(1:numel(xp))+4*numel(xp);
assert(isequal(B,A(r,:)));
failed=false;
try, system_matrix(N,0,2*xp); catch, failed=true; end
assert(failed,'Wrong detector spacing accepted');
fprintf('System matrix hand checks passed.\n');
end
