function eigenMatrices = fluidSolidInteraction(solidMatrices, insideFluidMatrices,outsideFluidMatrices,tube,material)

K2So = solidMatrices.K2;          K0So = solidMatrices.K0;          MSo = solidMatrices.M;
K2Fi = insideFluidMatrices.K2;    K0Fi = insideFluidMatrices.K0;    MFi = insideFluidMatrices.M;
K2Fo = outsideFluidMatrices.K2;   K0Fo = outsideFluidMatrices.K0;   MFo = outsideFluidMatrices.M;

nu = material.nu;
ri = tube.SolidRadius;
h = tube.SolidThickness+tube.OutsideTissueThickness;

sizeSo = size(K2So,1);   sizeFi = insideFluidMatrices.size;

% Coupling
kpi = norm(K2So(:))/norm(K2Fi(:))*(1-2*nu);    
kpo = norm(K2So(:))/norm(K2Fo(:))*(1-2*nu);
K2 = blkdiag(K2Fi*kpi,K2So,K2Fo*kpo);
K0 = blkdiag(K0Fi*kpi,K0So,K0Fo*kpo);
M  = blkdiag(MFi*kpi,MSo,MFo*kpo);

% Solid-Inside Fluid Interaction at Boundary
nFi = +1;   nFo = -1;
K0(sizeFi+sizeSo/3+1, sizeFi) = - nFi * kpi * (ri);
M(sizeFi, sizeFi+sizeSo/3+1) =        nFi * (ri);

% Solid-Outside Fluid Interaction at Boundary
K0(sizeFi+2*sizeSo/3, sizeFi+sizeSo+1) =  -nFo * kpo  *(ri + h);
M(sizeFi+sizeSo+1, sizeFi+2*sizeSo/3) =        nFo   * (ri + h);
eigenMatrices.K2 = K2; eigenMatrices.K0 = K0;  eigenMatrices.M = M;

return