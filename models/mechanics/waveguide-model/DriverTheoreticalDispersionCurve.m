% mathematics explained in Astaneh et al. 2017 "Arterial waveguide model
% for SWE"

clc
clear
close all
tic
freq = linspace(1,2000,500);
w = 2*pi*freq;
tube.SolidRadius = 0.0030;
tube.SolidThickness = 0.0010;
tube.OutsideTissueThickness = 0.000;
material.wallDensity = 1000;
material.veModel = "Voigt";%"Fractional-Voigt" or "Voigt"

if strcmp(material.veModel, 'Voigt')
    % Voigt: G0(1+1i*tau*omega) or G0(1+tau*d/dt)
    material.Solid.tau = 0.055e-3;
    material.Solid.G0 = 200e+3;
    material.OutsideTissue.tau = 0.055e-3;
    material.OutsideTissue.G0 = 100e+3;
elseif strcmp(material.veModel, 'Fractional-Voigt')
    % Fractional-Voigt: G0+G1(1i*omega)^alpha
    material.Solid.G0 = 00e+3;
    material.Solid.G1 = 200e+3;
    material.Solid.alpha = 0.15;
    material.OutsideTissue.G0 = 00e+3;
    material.OutsideTissue.G1 = 200e+3;
    material.OutsideTissue.alpha = 0.15;
    
end

for circumferentialOrder = 3:3
    Cp = ComputeTheoreticalDispersion(w,tube,material,circumferentialOrder);
    if circumferentialOrder == 0
        figure(1);
        title = 'Circumferential order = 0 (Longitudinal Modes)';
    elseif circumferentialOrder == 1
        figure(2)
        title='Circumferential order = 1 (Flexural Modes)';
    elseif circumferentialOrder == 2
        figure(3)
        title='Circumferential order = 2 (Flexural Modes)';
    elseif circumferentialOrder == 3
        figure(4)
        title='Circumferential order = 3 (Flexural Modes)';
    end
    hold on
    plotLineTemp(freq, Cp, 'Frequency(Hz)', ...
        'C_p(m/s)', title, 1, "r-", [], [0 40] )
end
toc



