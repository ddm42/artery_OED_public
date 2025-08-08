function Dpq = calculateStiffnessTensor(cp, cs, rho)
Lr = zeros(6,3);  Lr(1,1) = 1;   Lr(5,3) = 1;   Lr(6,2) = 1;
Lt = zeros(6,3);  Lt(2,2) = 1;   Lt(4,3) = 1;   Lt(6,1) = 1;
Lz = zeros(6,3);  Lz(3,3) = 1;   Lz(4,2) = 1;   Lz(5,1) = 1;
Lo = zeros(6,3);  Lo(2,1) = 1;   Lo(6,2) = -1;


Dmat(1,1) = rho*cp^2;           Dmat(2,2) = Dmat(1,1);    Dmat(3,3) = Dmat(1,1);
Dmat(4,4) = rho*cs^2;           Dmat(5,5) = Dmat(4,4);    Dmat(6,6) = Dmat(4,4);
Dmat(1,2) = rho*(cp^2-2*cs^2);  Dmat(1,3) = Dmat(1,2);    Dmat(2,3) = Dmat(1,2);
Dmat(2,1) = Dmat(1,2);                           Dmat(3,1) = Dmat(1,2);    Dmat(3,2) = Dmat(1,2);

Dmat1 = Dmat;       Dmat1(1:3,1:3) = 0;     % for full integration
Dmat2 = Dmat;       Dmat2(4:6,4:6) = 0;     % for reduced integration

Dpq.Drr1 = Lr'*Dmat1*Lr;  Dpq.Drt1 = Lr'*Dmat1*Lt;    Dpq.Drz1 = Lr'*Dmat1*Lz;
Dpq.Dtt1 = Lt'*Dmat1*Lt;  Dpq.Dtz1 = Lt'*Dmat1*Lz;    Dpq.Dzz1 = Lz'*Dmat1*Lz;
Dpq.Dr1 = Lr'*Dmat1*Lo;   Dpq.Dt1 = Lt'*Dmat1*Lo;     Dpq.Dz1 = Lz'*Dmat1*Lo;
Dpq.Doo1 = Lo'*Dmat1*Lo;

Dpq.Drr2 = Lr'*Dmat2*Lr;  Dpq.Drt2 = Lr'*Dmat2*Lt;   Dpq.Drz2 = Lr'*Dmat2*Lz;
Dpq.Dtt2 = Lt'*Dmat2*Lt;  Dpq.Dtz2 = Lt'*Dmat2*Lz;   Dpq.Dzz2 = Lz'*Dmat2*Lz;
Dpq.Dr2 = Lr'*Dmat2*Lo;   Dpq.Dt2 = Lt'*Dmat2*Lo;    Dpq.Dz2 = Lz'*Dmat2*Lo;
Dpq.Doo2 = Lo'*Dmat2*Lo;

return