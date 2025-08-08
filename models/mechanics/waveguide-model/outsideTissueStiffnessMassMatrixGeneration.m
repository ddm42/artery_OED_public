function [K, M] = outsideTissueStiffnessMassMatrixGeneration(tube,descritization,material, Dpq)
parameter.nDivS = descritization.nOutsideTissue;
parameter.feOrder = descritization.orderOutsideTissue;
parameter.rho= material.wallDensity;
parameter.h = tube.OutsideTissueThickness;
parameter.Ri = tube.SolidRadius+tube.SolidThickness;
[K, M] = calculateMassStiffness(parameter,Dpq);
end

