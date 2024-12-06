% Linear Array Imaging Example
%
% This example shows how to generate a focused pressure field with a subaperture of a linear array transducer.
addpath("G:\My Drive\1_Work-Duke-Research\Artery_Research\field_II\MUST")

% Download the properties of a 7.6-MHz 128-element uniform linear array in a structure param by using GETPARAM.
param = getparam('L11-5v');

% Calculate the positions of the elements (for visualization). 
L = param.pitch*(param.Nelements-1); % array aperture (in m)
xe = linspace(-0.5,0.5,param.Nelements)*L;
ze = zeros(1,param.Nelements);

% Create a linear "sub-array" with 24 elements.
param_suba = param; % must be a deep copy
param_suba.Nelements = 24;

% Define a focus location at xf = 0 cm, zf = 2.5 cm, relative to the sub-array
xf = 0; zf = 2.5e-2; % focus position (in m)

% Calculate the transmit time delays (in s) for the sub-array.
txdel_suba = txdelay(xf,zf,param_suba); % in s

% Obtain the transmit time delays (in s) for the (complete) array...
% ... when firing with elements #1 to #24
txdel_1to24 = NaN(1,128);
txdel_1to24(1:24) = txdel_suba;

% ... when firing with elements #91 to #114
txdel_91to114 = NaN(1,128);
txdel_91to114(91:114) = txdel_suba;

% Simulate the pressure fields by using PFIELD.
% First define an image grid.
x = linspace(-2.5e-2,2.5e-2,150); % in m
z = linspace(0,5e-2,150); % in m
[x,z] = meshgrid(x,z);

% The function PFIELD yields the root-mean-square (RMS) pressure fields.
P_1to24 = pfield(x,z,txdel_1to24,param);
P_91to114 = pfield(x,z,txdel_91to114,param);

% Display the acoustic pressure field when firing elements #1 to #24.
imagesc(x(1,:)*1e2,z(:,1)*1e2,20*log10(P_1to24/max(P_1to24,[],'all')))
clim([-20 0]) % dynamic range = [-20,0] dB
c = colorbar;
c.YTickLabel{end} = '0 dB';
colormap hot
axis equal ij tight
xlabel('x (cm)'), ylabel('z (cm)')
title('Focused wave with elements #1 to #24')

hold on
plot(xe*1e2,ze*1e2,'g','Linewidth',5)
plot(xe(1:24)*1e2,ze(1:24)*1e2,'r','Linewidth',5)
hold off

%% Plot
% Display the acoustic pressure field when firing elements #91 to #114.
imagesc(x(1,:)*1e2,z(:,1)*1e2,20*log10(P_91to114/max(P_91to114,[],'all')))
clim([-20 0]) % dynamic range = [-20,0] dB
c = colorbar;
c.YTickLabel{end} = '0 dB';
colormap hot
axis equal ij tight
xlabel('x (cm)'), ylabel('z (cm)')
title('Focused wave with elements #91 to #114')

hold on
plot(xe*1e2,ze*1e2,'g','Linewidth',5)
plot(xe(91:114)*1e2,ze(91:114)*1e2,'r','Linewidth',5)
hold off





















