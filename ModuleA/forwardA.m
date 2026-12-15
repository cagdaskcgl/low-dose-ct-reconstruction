function S = forwardA(mu,dx,V,I0,seed)
% mu in mm^-1, dx in mm. Columns are parallel views in degrees.
validateattributes(mu,{'double'},{'2d','square','real','finite','nonnegative','nonempty'});
validateattributes(dx,{'numeric'},{'scalar','real','positive','finite'});
validateattributes(V,{'numeric'},{'scalar','real','positive','integer','finite'});
S.theta=(0:V-1)*(180/V);
[R,xp]=radon(mu,S.theta);
S.xp=xp(:); S.s_mm=S.xp*dx; S.dx=dx; S.N=size(mu,1);
S.clean=dx*R;
S=doseA(S,I0,seed);
end
