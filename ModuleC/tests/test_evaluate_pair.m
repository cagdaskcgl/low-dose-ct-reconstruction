function test_evaluate_pair
x=reshape(linspace(0,1,64),8,8);
q=evaluate_pair(x,x);
assert(q.MSE==0 && isinf(q.PSNR_dB) && abs(q.SSIM-1)<1e-10);
y=x+0.1; q=evaluate_pair(x,y);
assert(abs(q.MSE-0.01)<1e-12 && abs(q.PSNR_dB-20)<1e-10);
s=false(8); b=false(8); s(1,1:2)=true; b(2,1:2)=true;
z=zeros(8); z(1,1:2)=[2 4]; z(2,1:2)=[0 2];
q=evaluate_pair(z,z,s,b);
assert(abs(q.CNR-1)<1e-12);
q=evaluate_pair(zeros(8),zeros(8),s,b,1);
assert(isnan(q.CNR) && q.CNRStatus=="Undefined zero ROI variance");
q=evaluate_pair(z,z+0.1*(1+eps*reshape(1:64,8,8)),~s & ~b & (1:8)'==5,~s & ~b & (1:8)'==6);
assert(isnan(q.CNR),'Rounding error must not count as noise');
fprintf('Known-pair metric checks passed.\n');
end
