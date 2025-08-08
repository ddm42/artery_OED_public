function arf = characterizeARFfourierDomain(kx,omega)

[x,t] = transformVariable(kx,omega);
sigmaX = 2e-04; 
sigmaTheta = 0.25;
arf.fx = 3.5*exp(-x.^2/(2*sigmaX^2));
arf.fkx = ifftshift(fft(fftshift(arf.fx)));

% theta direction:
zLength = 108;
deg_1 = 1/180*pi;
theta1 = linspace(-pi, -pi/2-deg_1, zLength/2);
theta2 = linspace(-pi/2, pi/2, zLength);
theta3 = linspace(pi/2+deg_1, pi-deg_1, zLength/2/2);
arf.theta = [theta1 theta2 theta3];
arfCoeffTheta = 3.5*exp(-arf.theta.^2/(2*sigmaTheta^2));

% Fourier series coefficients:
mode = 0:16;
arf.ftheta = ones(length(mode),1);
for iMode = 1:length(mode)
    arfModeFourier = arfCoeffTheta.*cos(mode(iMode)*arf.theta);
    arf.ftheta(iMode) = 1/pi*trapz(arf.theta,arfModeFourier);
end

if(mode(1) == 0)
    arf.ftheta(1) = arf.ftheta(1)/2;
end

% Time direction:
arf.tWidth = 4e-04;
arf.ft = zeros(size(t));
arf.ft(t<=arf.tWidth & t>1.e-15) = 1;
arf.fomega = ifftshift(fft(fftshift(arf.ft)));

return

