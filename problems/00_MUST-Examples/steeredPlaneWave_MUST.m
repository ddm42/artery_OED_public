% Steered Plane Wave Example
% 
% This example shows how to simulated a steered plane wave with a linear 
% vascular transducer.
addpath("G:\My Drive\1_Work-Duke-Research\Artery_Research\field_II\MUST")

% Download the properties of a 7.6-MHz 128-element uniform linear array 
% in a structure param by using GETPARAM.
param = getparam('L11-5v');

% Calculate the transmit delays for a plane wave steered at +10 degrees
tilt = 10/180*pi; % tilt angle in rad
txdel = txdelay(param,tilt); % in s

% Use PFIELD to simulate the pressure field.
% First define the image grid.
x = linspace(-4e-2,4e-2,150); % in m
z = linspace(0,8e-2,150); % in m
[x,z] = meshgrid(x,z);

% The function PFIELD yields the root-mean-square (RMS) pressure field.
P = pfield(x,z,txdel,param);

% Display the RMS acoustic pressure field.
figure(1)
imagesc(x(1,:)*1e2,z(:,1)*1e2,20*log10(P/max(P,[],'all')))
clim([-20 0]) % dynamic range = [-20,0] dB
c = colorbar;
c.YTickLabel{end} = '0 dB';
colormap hot
axis equal ij tight
xlabel('x (cm)'), ylabel('z (cm)')
title('A steered plane wave with a linear array')

% Calculate the positions of the element centers.
L = param.pitch*(param.Nelements-1); % array aperture (in m)
xe = linspace(-0.5,0.5,param.Nelements)*L;
ze = zeros(1,param.Nelements);
hold on
plot(xe*1e2,ze*1e2,'g','Linewidth',5)
hold off


% Add an attenuation coefficient.
param.attenuation = 0.5; % attenuation coefficient (in dB/cm/MHz)

% Calculate the pressure field and compare.
figure(2)
P = pfield(x,z,txdel,param);

imagesc(x(1,:)*1e2,z(:,1)*1e2,20*log10(P/max(P,[],'all')))
clim([-20 0]) % dynamic range = [-20,0] dB
c = colorbar;
c.YTickLabel{end} = '0 dB';
colormap hot
axis equal ij tight
xlabel('x (cm)'), ylabel('z (cm)')
title('A plane wave with an attenuation coefficient of 0.5 dB/cm/MHz')

hold on
plot(xe*1e2,ze*1e2,'g','Linewidth',5)
hold off


























