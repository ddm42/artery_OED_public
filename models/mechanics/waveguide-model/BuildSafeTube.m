function [material,descritization] = BuildSafeTube(material,descritization)
% purpose: define material properties and descritization parameters

material.nu = 0.4999;                  % Poisson's ratio
material.roFo = 1000;                  % Fluid Density (kg/m3)
material.roFi = 1000;                  % Fluid Density (kg/m3)
material.cFo = sqrt(2.2e+6); 
material.cFi = sqrt(2.2e+6); 
% setGlobalWaveVel();                    % set Fluid Pressure Wave Velocity 

descritization.nDivFo = 20;%9;             % Number of Elements in radial Direction for [infinite] fluid outside
descritization.L1Fo = 1e-4;            % 1st Layer Length: Lj=  L1  * alpha ^ (j-1)
descritization.alphaFo = 1.5;
descritization.nDivFi = 1;
descritization.orderFi = 5;%7
descritization.nDivS = 2;%2             % Number of Elements in radial Direction for solid layer (could be multilayered and thus a vector)
descritization.orderS = 8;
descritization.nOutsideTissue = 2;%2
descritization.orderOutsideTissue = 8;

return