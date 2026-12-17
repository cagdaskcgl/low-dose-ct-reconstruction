function test_evaluate_inside
% Inside metrics: known answers, and they ignore errors outside the mask.
x=zeros(40); x(11:30,11:30)=1; mask=object_mask(x);
assert(nnz(mask)==400);
y=x; y(mask)=y(mask)+0.1; q=evaluate_inside(x,y,mask);
assert(abs(q.PSNR_dB-20)<1e-9 && abs(q.Fraction-0.25)<1e-12);
far=y; far(1:3,1:3)=5;                          % far from the object
p=evaluate_inside(x,far,mask);
assert(p.PSNR_dB==q.PSNR_dB && abs(p.SSIM-q.SSIM)<1e-12);

% With the whole image as mask, both functions agree.
s=rng; guard=onCleanup(@() rng(s)); rng(1); y=x+0.1*randn(40); %#ok<NASGU>
a=evaluate_pair(x,y); b=evaluate_inside(x,y,true(40));
assert(abs(a.PSNR_dB-b.PSNR_dB)<1e-9 && abs(a.SSIM-b.SSIM)<1e-9);

% Full scale is the maximum of the whole reference, also outside the mask.
z=x; z(1,1)=2; b=evaluate_inside(z,z+0.1,mask); assert(b.Peak==2);

% Mask: holes are filled and smaller pieces are dropped.
ring=zeros(40); ring(11:30,11:30)=1; ring(15:20,15:20)=0; ring(1:4,36:40)=1;
assert(isequal(object_mask(ring),x>0));
disp('Inside metric checks passed.');
end
