% mathematics explained in Roy and Guddati 2022 "Full wave simulation..."
clc
clear
close all

tic
xtGrid.dx = 5.e-4;
xtGrid.dt = 5.e-5;
xtGrid.xMax = 60.e-3;%30.e-3;
xtGrid.tMax = 2*7.5e-3;%7.5e-3;
descritization.highestCircumferentialOrder = 8;
tube.SolidRadius = 0.0060;
tube.SolidThickness = 0.0010;
tube.OutsideTissueThickness = 0.000;
material.wallDensity = 1000;
material.veModel = "Voigt"; %"Fractional-Voigt" or "Voigt" or "Standard-Solid"

if strcmp(material.veModel, 'Voigt')
    % Voigt: G0(1+1i*tau*omega) or G0(1+tau*d/dt)
    material.Solid.tau = 0.25e-3;
    material.Solid.G0 = 200e+3;
    material.OutsideTissue.tau = 0.05e-3;
    material.OutsideTissue.G0 = 40e+3;
elseif strcmp(material.veModel, 'Fractional-Voigt')
    % Fractional-Voigt: G0+G1(1i*omega)^alpha
    material.Solid.G0 = 00e+3;
    material.Solid.G1 = 200e+3;
    material.Solid.alpha = 0.15;
    material.OutsideTissue.G0 = 00e+3;
    material.OutsideTissue.G1 = 200e+3;
    material.OutsideTissue.alpha = 0.15;
elseif strcmp(material.veModel, 'Standard-Solid')
    % Fractional-Voigt: (G0+1iw*tau*(G0+G1))/(1+1iw*tau)
    material.Solid.G0 = 200e+3; %Pa
    material.Solid.G1 = 200e+3; %Pa
    material.Solid.tau = 0.05e-3; %sec
    material.OutsideTissue.G0 = 10e+3;
    material.OutsideTissue.G1 = 200e+3;
    material.OutsideTissue.tau = 0.05e-3;


end

% Time-Domain approach only works for Voigt model (Kelvin-Voigt)
approach = "Time-Domain"; %"Time-Domain" or "Frequency-Domain"
response = FullWaveSimulation(tube,material,descritization,xtGrid,approach);

% Plot response
figure(5);
plotImageTemp(response.t,response.x,response.v', ...
    't(sec)','x(m)','Response: Voigt Model',[],[],[-0.02 0.07])
toc



