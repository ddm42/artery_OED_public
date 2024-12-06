field_init
% Set initial parameters
f0=3e6; % Transducer center frequency [Hz]
fs=100e6; % Sampling frequency [Hz]
c=1540; % Speed of sound [m/s]
lambda=c/f0; % Wavelength [m]
height=5/1000; % Height of element [m]
width=1/1000; % Width of element [m]
kerf=width/4; % Distance between transducer elements [m]
N_elements=32; % Number of elements
focus=[0 0 40]/1000; % Initial electronic focus
% Define the transducer
Th = xdc_linear_array (N_elements, width, height, kerf, 2, 3, focus);
% Set the impulse response and excitation of the emit aperture
impulse_response=sin(2*pi*f0*(0:1/fs:2/f0));
impulse_response=impulse_response.*hanning(max(size(impulse_response)))';
xdc_impulse (Th, impulse_response);
excitation=sin(2*pi*f0*(0:1/fs:2/f0));
xdc_excitation (Th, excitation);
% Do the calculation
[v,t]=calc_scat_multi (Th, Th, [0 0 20]/1000, 1);
% Plot the individual responses
subplot(211)
[N,M]=size(v);
v=v/max(max(v));
for i=1:N_elements
    plot((0:N-1)/fs+t,v(:,i)+i), hold on
end
hold off
title('Individual traces')
xlabel('Time [s]')
ylabel('Normalized response')
subplot(212)
plot((0:N-1)/fs+t,sum(v'))
title('Summed response')
xlabel('Time [s]')
ylabel('Normalized response')

field_end