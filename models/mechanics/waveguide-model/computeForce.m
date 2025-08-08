function F = computeForce(tube,descritization)
% F.nodalForceIndex is the indices of the eigenvector associated with the
% outer wall motion

nDivS = descritization.nDivS;
feOrderS = descritization.orderS;
nenS = feOrderS+1; nelS = sum(nDivS); numnodS = nelS*(nenS-1)+1;
h = tube.SolidThickness;
Ri = tube.SolidRadius;
x = zeros(1,nelS*(nenS-1)+1);  connS = zeros(nenS,nelS);

for k = 1:nDivS
    b = (k-1)*(nenS-1) + 1;
    e = k*(nenS-1) + 1;
    x(b:e) = x(b) + ((1:nenS)-1)*((h/nDivS)/(nenS-1));
end

for i = 1:nenS
    connS(i,1:nelS) = i:nenS-1:numnodS-(nenS-i);
end
x = x + Ri;
Krr = zeros(3*numnodS);
fGlobal = zeros(3*numnodS,1);
[GP_x, GP_wt] = gaussQuad(ceil((2*feOrderS+1)/2)); 
GP = [GP_x; GP_wt];

for k = 1:nDivS
    nde = connS(:,k);  ndeE_r = 3*nde-2;
    for gpos = GP
        s = gpos(1); wt = gpos(2);
        [N,Bs] = shapeFunctions(s,nenS);
        L = x(nde(end)) - x(nde(1));    detJ = L/2;
        fGlobal(ndeE_r,1) = fGlobal(ndeE_r,1) + N.'*detJ*wt;
    end
end

r = 1:3:size(Krr,1)-2;  fGlobal = fGlobal(r,1);
nDivFi = descritization.nDivFi;
nDivFo = descritization.nDivFo;
feOrderInsideFluid = descritization.orderFi;
nDivS = descritization.nDivS;
feOrderS = descritization.orderS;
numnodFi = nDivFi*feOrderInsideFluid+1;
numnodFo = nDivFo*1+1;

if tube.OutsideTissueThickness >=1e-10
    nDivOT = descritization.nOutsideTissue;
    feOrderOT = descritization.orderOutsideTissue;
    numnodS = 3*((nelS*feOrderS+nDivOT*feOrderOT)+1);
    F.nodalForceContrib = zeros(numnodFi+numnodS+(numnodFo-1),1);
    F.nodalForceIndex = (1+numnodFi+1*((nDivS*feOrderS+nDivOT*feOrderOT)+1)):(numnodFi+2*((nDivS*feOrderS+nDivOT*feOrderOT)+1));
else
    numnodS = 3*((nelS*feOrderS)+1);
    F.nodalForceContrib = zeros(numnodFi+numnodS+(numnodFo-1),1);
    F.nodalForceIndex = (1+numnodFi+1*((nDivS*feOrderS)+1)):(numnodFi+2*((nDivS*feOrderS)+1));
end

F.nodalForceIndex = F.nodalForceIndex(1:length(fGlobal));
F.nodalForceContrib(F.nodalForceIndex) = fGlobal;


return