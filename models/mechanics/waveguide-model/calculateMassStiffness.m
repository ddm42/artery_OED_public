function [K, M] = calculateMassStiffness(parameter,Dpq)
rho = parameter.rho; 
h = parameter.h; % solid thickness
Ri = parameter.Ri; % inner radius
nDivS = parameter.nDivS; % number of ELEMENTS
feOrder = parameter.feOrder;
nenS = parameter.feOrder+1; % number of nodes per element
nelS = sum(nDivS);  % number of elements in the solid
numnodS = nelS*(nenS-1)+1; % number of total nodes
x = zeros(1,nelS*(nenS-1)+1); 
connS = zeros(nenS,nelS);

for k = 1:nDivS % for each element
    b = (k-1)*(nenS-1) + 1; % beginning node
    e = k*(nenS-1) + 1; % end node
    x(b:e) = x(b) + ((1:nenS)-1)*((h/nDivS)/(nenS-1));
end

for i = 1:nenS
    connS(i,1:nelS) = i:nenS-1:numnodS-(nenS-i);
end
x = x + Ri; % x values for each node

Krr = zeros(3*numnodS);
Krt = Krr;   Krz = Krr;   Ktt = Krr;  Ktz = Krr;    Kzz = Krr;
Kr = Krr;    Kt = Krr;    Kz = Krr;   Koo = Krr;    M = Krr;

% STIFFNESS
[GP_x, GP_wt]  = gaussQuad(ceil((2*feOrder+1)/2));
GP = [GP_x; GP_wt];
[GP_x, GP_wt]  = gaussQuad(ceil((2*feOrder+1)/2 - 1));
GP_reduced = [GP_x; GP_wt];

for k = 1:nDivS
    nde = connS(:,k); ndeE = [3*nde-2 3*nde-1  3*nde]'; ndeE = ndeE(:);
    for gpos = GP
        s = gpos(1); wt = gpos(2);
        [N,Bs] = shapeFunctions(s,nenS);
        r = N*x(nde).'; N = kron(N,eye(3));
        L = x(nde(end)) - x(nde(1));   detJ = L/2;   B = Bs/detJ;  B = kron(B,eye(3));


        Krr(ndeE,ndeE) = Krr(ndeE,ndeE)  + (B.'*Dpq.Drr1*B)      *(detJ*wt*r);
        Krt(ndeE,ndeE) = Krt(ndeE,ndeE)  + (B.'*Dpq.Drt1*N)      *(detJ*wt*r)*(1i/r);
        Krz(ndeE,ndeE) = Krz(ndeE,ndeE)  + (B.'*Dpq.Drz1*N)      *(detJ*wt*r)*(1i);
        Kr(ndeE,ndeE) = Kr(ndeE,ndeE)    + (B.'*Dpq.Dr1*N)       *(detJ*wt*r)*(1/r);
        Kr(ndeE,ndeE) = Kr(ndeE,ndeE)    + (N.'*Dpq.Dr1.'*B)     *(detJ*wt*r)*(1/r);
        Kt(ndeE,ndeE) = Kt(ndeE,ndeE)    + (N.'*Dpq.Dt1.'*N)     *(detJ*wt*r)*(1i/r^2);
        Kz(ndeE,ndeE) = Kz(ndeE,ndeE)    + (N.'*Dpq.Dz1.'*N)     *(detJ*wt*r)*(1i/r);
        Koo(ndeE,ndeE) = Koo(ndeE,ndeE)  + (N.'*Dpq.Doo1*N)      *(detJ*wt*r)*(1/r^2);
        Krt(ndeE,ndeE) = Krt(ndeE,ndeE)  - (N.'*Dpq.Drt1.'*B)    *(detJ*wt*r)*(1i/r);
        Ktt(ndeE,ndeE) = Ktt(ndeE,ndeE)  + (N.'*Dpq.Dtt1*N)      *(detJ*wt*r)*(1/r^2);
        Ktz(ndeE,ndeE) = Ktz(ndeE,ndeE)  + (N.'*Dpq.Dtz1*N)      *(detJ*wt*r)*(1/r);
        Kt(ndeE,ndeE) = Kt(ndeE,ndeE)    - (N.'*Dpq.Dt1*N)       *(detJ*wt*r)*(1i/r^2);
        Krz(ndeE,ndeE) = Krz(ndeE,ndeE)  - (N.'*Dpq.Drz1.'*B)    *(detJ*wt*r)*(1i);
        Ktz(ndeE,ndeE) = Ktz(ndeE,ndeE)  + (N.'*Dpq.Dtz1.'*N)    *(detJ*wt*r)*(1/r);
        Kzz(ndeE,ndeE) = Kzz(ndeE,ndeE)  + (N.'*Dpq.Dzz1*N)      *(detJ*wt*r);
        Kz(ndeE,ndeE) = Kz(ndeE,ndeE)    - (N.'*Dpq.Dz1*N)       *(detJ*wt*r)*(1i/r);
        M(ndeE,ndeE) = M(ndeE,ndeE)      + (N.'*eye(3,3)*N)      *(detJ*wt*r)*rho;

    end

    % reduced integration part
    for gpos = GP_reduced
        s = gpos(1); wt = gpos(2);
        [N,Bs] = shapeFunctions(s,nenS);
        r = N*x(nde).'; N = kron(N,eye(3));
        L = x(nde(end)) - x(nde(1));    detJ = L/2;   B = Bs/detJ;   B = kron(B,eye(3));

        Krr(ndeE,ndeE) = Krr(ndeE,ndeE)  + (B.'*Dpq.Drr2*B)      *(detJ*wt*r);
        Krt(ndeE,ndeE) = Krt(ndeE,ndeE)  + (B.'*Dpq.Drt2*N)      *(detJ*wt*r)*(1i/r);
        Krz(ndeE,ndeE) = Krz(ndeE,ndeE)  + (B.'*Dpq.Drz2*N)      *(detJ*wt*r)*(1i);
        Kr(ndeE,ndeE) = Kr(ndeE,ndeE)    + (B.'*Dpq.Dr2*N)       *(detJ*wt*r)*(1/r);
        Kr(ndeE,ndeE) = Kr(ndeE,ndeE)    + (N.'*Dpq.Dr2.'*B)     *(detJ*wt*r)*(1/r);
        Kt(ndeE,ndeE) = Kt(ndeE,ndeE)    + (N.'*Dpq.Dt2.'*N)     *(detJ*wt*r)*(1i/r^2);
        Kz(ndeE,ndeE) = Kz(ndeE,ndeE)    + (N.'*Dpq.Dz2.'*N)     *(detJ*wt*r)*(1i/r);
        Koo(ndeE,ndeE) = Koo(ndeE,ndeE)  + (N.'*Dpq.Doo2*N)      *(detJ*wt*r)*(1/r^2);
        Krt(ndeE,ndeE) = Krt(ndeE,ndeE)  - (N.'*Dpq.Drt2.'*B)    *(detJ*wt*r)*(1i/r);
        Ktt(ndeE,ndeE) = Ktt(ndeE,ndeE)  + (N.'*Dpq.Dtt2*N)      *(detJ*wt*r)*(1/r^2);
        Ktz(ndeE,ndeE) = Ktz(ndeE,ndeE)  + (N.'*Dpq.Dtz2*N)      *(detJ*wt*r)*(1/r);
        Kt(ndeE,ndeE) = Kt(ndeE,ndeE)    - (N.'*Dpq.Dt2*N)       *(detJ*wt*r)*(1i/r^2);
        Krz(ndeE,ndeE) = Krz(ndeE,ndeE)  - (N.'*Dpq.Drz2.'*B)    *(detJ*wt*r)*(1i);
        Ktz(ndeE,ndeE) = Ktz(ndeE,ndeE)  + (N.'*Dpq.Dtz2.'*N)    *(detJ*wt*r)*(1/r);
        Kzz(ndeE,ndeE) = Kzz(ndeE,ndeE)  + (N.'*Dpq.Dzz2*N)      *(detJ*wt*r);
        Kz(ndeE,ndeE) = Kz(ndeE,ndeE)    - (N.'*Dpq.Dz2*N)       *(detJ*wt*r)*(1i/r);
    end
end

K.Krr = Krr;  K.Kzz = Kzz;  K.Krz = Krz;  K.Kr = Kr;    K.Kz = Kz;
K.Koo = Koo;  K.Kt = Kt;    K.Ktt = Ktt;  K.Krt = Krt;  K.Ktz = Ktz;


return



