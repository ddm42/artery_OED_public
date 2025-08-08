function outsideFluidMatrices = outsideFluidContribution(tube,material,descritization,circumferential_order)

% global cFo;
roFo = material.roFo;
cFo = material.cFo;
layer_div = descritization.nDivFo;
pL1 = descritization.L1Fo;
pAlp = descritization.alphaFo;
h = tube.OutsideTissueThickness;
ri = tube.SolidRadius+tube.SolidThickness;

connFo = zeros(2,layer_div);
for i = 1:2
    connFo(i,:) = i:1:layer_div+i-1;
end

Lpmdl = pL1*pAlp.^[0:layer_div-1];
xFo = cumsum([0 Lpmdl]) + ri + sum(h);

GP = [0; 2];  KrrFo = zeros(layer_div + 1); KttFo = KrrFo; KzzFo = KrrFo; MFo = KrrFo;
for k = 1:layer_div
    nde = connFo(:,k); nde = nde(:);
    for gpos = GP
        s = gpos(1);  wt = gpos(2);
        N = 1/2*[(1-s) (1+s)]; Bs = 1/2*[-1 1];
        L = xFo(nde(end)) - xFo(nde(1));  detJ = L/2;   B = Bs/detJ;
        r = N*xFo(nde).';
        KrrFo(nde,nde) = KrrFo(nde,nde)    +   (B.'*B)*(detJ*wt*r/roFo);
        KttFo(nde,nde) = KttFo(nde,nde)    +   (N.'*N)*(detJ*wt*r/roFo)*(1/r^2);
        KzzFo(nde,nde) = KzzFo(nde,nde)    +   (N.'*N)*(detJ*wt*r/roFo);
        MFo(nde,nde) = MFo(nde,nde)        +   (N.'*N)*(detJ*wt*r/roFo/cFo^2);
    end
end

% Outside Fluid Contribution to Eigen Problem
KrrFo = KrrFo(1:end-1,1:end-1);   KttFo = KttFo(1:end-1,1:end-1);
KzzFo = KzzFo(1:end-1,1:end-1);   MFo = MFo(1:end-1,1:end-1);

outsideFluidMatrices.size = size(KrrFo,1);
outsideFluidMatrices.M = MFo;
outsideFluidMatrices.K2 = KzzFo;
outsideFluidMatrices.K0 = (KrrFo + KttFo*circumferential_order^2);

return