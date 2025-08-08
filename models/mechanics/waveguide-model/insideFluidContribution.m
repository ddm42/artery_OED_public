function insideFluidMatrices = insideFluidContribution(tube,material,descritization,circumferential_order)

% global cFi;
roFi = material.roFi;
cFi = material.cFi;
nDivFi = descritization.nDivFi;
feOrder = descritization.orderFi;
Ri = tube.SolidRadius;

[GP_x, GP_wt]  = gaussQuad(ceil((2*feOrder+1)/2));
GP = [GP_x;GP_wt];
nenFi = feOrder+1; nelFi = nDivFi;  numnodFi = nelFi*(nenFi-1)+1;  connFi = zeros(nenFi,nelFi);
xFi = zeros(1,nelFi*(nenFi-1)+1);  j = 0;

for i = 1:nDivFi
    j = j+1;
    b = (j-1)*(nenFi-1)+1; 
    e = j*(nenFi-1)+1;
    xFi(b:e) = xFi(b) + ((1:nenFi)-1)*((Ri/nDivFi)/(nenFi-1));
end
for i = 1:nenFi
    connFi(i,1:nelFi) = i:nenFi-1:numnodFi-(nenFi-i);
end

KrrFi = zeros(numnodFi);  KttFi = KrrFi;  KzzFi = KrrFi;  MFi = KrrFi;
for k = 1:nDivFi
    nde = connFi(:,k); nde = nde(:);
    for gpos = GP
        s = gpos(1);  wt = gpos(2);
        [N,Bs] = shapeFunctions(s,nenFi);
        r = N*xFi(nde).';

        J = Bs*xFi(:,connFi(1:nenFi,k)).';    detJ = det(J);    B = Bs/detJ;
        KrrFi(nde,nde) = KrrFi(nde,nde)   +  (B.'*B)*(detJ*wt*r/roFi);
        KttFi(nde,nde) = KttFi(nde,nde)   +  (N.'*N)*(detJ*wt*r/roFi)*(1/r^2);
        KzzFi(nde,nde) = KzzFi(nde,nde)   +  (N.'*N)*(detJ*wt*r/roFi);
        MFi(nde,nde) = MFi(nde,nde)       +  (N.'*N)*(detJ*wt*r/roFi/cFi^2);
    end
end

%Inside Fluid Contribution to Eigen Problem
insideFluidMatrices.size = size(KrrFi,1);
insideFluidMatrices.M = MFi;
insideFluidMatrices.K2 = KzzFi;
insideFluidMatrices.K0 = (KrrFi + KttFi*circumferential_order^2);

return