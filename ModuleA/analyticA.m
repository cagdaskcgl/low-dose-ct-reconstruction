function P=analyticA(E,s,theta,radius,scale)
% Exact chord lengths for continuous signed ellipses.
P=zeros(numel(s),numel(theta));
for j=1:size(E,1)
    a=radius*E(j,2); b=radius*E(j,3);
    center=radius*(E(j,4)*cosd(theta)+E(j,5)*sind(theta));
    h=hypot(a*cosd(theta-E(j,6)),b*sind(theta-E(j,6)));
    t=(s(:)-center)./h;
    P=P+scale*E(j,1)*(2*a*b./h).*sqrt(max(0,1-t.^2));
end
end
