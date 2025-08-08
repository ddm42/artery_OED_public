function [K, M] = solidStiffnessMassMatrixGeneration(tube,descritization,material, Dpq)
parameter.nDivS = descritization.nDivS;
parameter.feOrder = descritization.orderS;
parameter.rho= material.wallDensity;
parameter.h = tube.SolidThickness;
parameter.Ri = tube.SolidRadius;
[K, M] = calculateMassStiffness(parameter,Dpq);
return

