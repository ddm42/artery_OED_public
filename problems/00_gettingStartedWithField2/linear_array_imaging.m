% Daniel Michael
%
% linear_array_imaging

% Example of use of the new Field II program running under Matlab
%
% This example shows how a linear array B-mode system scans an image
%
% This script assumes that the field_init procedure has been called
%
% Example by Joergen Arendt Jensen, Version 2.0, March 22, 2011.
% Generate the transducer apertures for send and receive

field_init

f0=3e6; % Transducer center frequency [Hz]
fs=100e6; % Sampling frequency [Hz]
c=1540; % Speed of sound [m/s]
lambda=c/f0; % Wave length [m]
width=lambda; % Width of element
element_height=5/1000; % Height of element [m]
kerf=width/20; % Kerf [m]
focus=[0 0 50]/1000; % Fixed focal point [m]
N_elements=192; % Number of elements in the transducer
N_active=64; % Active elements in the transducer

% Set the sampling frequency
set_sampling(fs);
% Generate aperture for emission
emit_aperture = xdc_linear_array (N_elements, width, element_height, kerf, 1, 5, focus);
% Set the impulse response and excitation of the emit aperture
impulse_response=sin(2*pi*f0*(0:1/fs:2/f0));
impulse_response=impulse_response.*hanning(max(size(impulse_response)))';
xdc_impulse (emit_aperture, impulse_response);
excitation=sin(2*pi*f0*(0:1/fs:2/f0));
xdc_excitation (emit_aperture, excitation);
% Generate aperture for reception
receive_aperture = xdc_linear_array (N_elements, width, element_height, kerf, 1, 5, focus);
% Set the impulse response for the receive aperture
xdc_impulse (receive_aperture, impulse_response);
% Load the computer phantom
[phantom_positions, phantom_amplitudes] = cyst_phantom(10000);
% Do linear array imaging
no_lines=N_elements-N_active+1; % Number of A-lines in image
dx=width; % Increment for image
z_focus=50/1000;
% Pre-allocate some storage
image_data=zeros(1,no_lines);
for i=1:no_lines
    i
    % Find position for imaging
    x=(i-1-no_lines/2)*dx;
    % Set the focus for this direction
    xdc_center_focus (emit_aperture, [x 0 0]);
    xdc_focus (emit_aperture, 0, [x 0 z_focus]);
    xdc_center_focus (receive_aperture, [x 0 0]);
    xdc_focus (receive_aperture, 0, [x 0 z_focus]);
    % Set the active elements using the apodization
    apo=[zeros(1, i-1) hamming(N_active)' zeros(1, N_elements-N_active-i+1)];
    xdc_apodization (emit_aperture, 0, apo);
    xdc_apodization (receive_aperture, 0, apo);
    % Calculate the received response
    [v, t1]=calc_scat(emit_aperture, receive_aperture, phantom_positions, phantom_amplitudes);
    % Store the result
    image_data(1:max(size(v)),i)=v;
    times(i) = t1; % first time that has voltage for this image line
end

% Free space for apertures
xdc_free (emit_aperture)
xdc_free (receive_aperture)

% Adjust the data in time and display it as
% a gray scale image
min_sample=min(times)*fs; % first sample from the receive aperture that has any voltage 
for i=1:no_lines
    rf_env=abs(hilbert([zeros(round(times(i)*fs-min_sample),1); image_data(:,i)])); % Hilbert(xr) --> xr + HT(xr)j
    env(1:size(rf_env,1),i)=rf_env;
end
% make logarithmic compression to a 60 dB dynamic range
% with proper units on the axis
env_dB=20*log10(env); % logarithmic compression for dB. No reference needed because it will be shifted and scaled for image.
env_dB=env_dB-max(max(env_dB)); % all values become negative here
env_dB=env_dB+60; % then they only show the top 60 dB as not black
env_gray=env_dB/60*127; % scaling to the range of the colormap gray(128)

% creating axis ranges
depth=((0:size(env,1)-1)+min_sample)/fs*c/2; % image y-axis
x=((1:no_lines)-no_lines/2)*dx; % image x-axis

% creating image
image(x*1000, depth*1000, env_gray) % the range arguments only needed the min and max values
xlabel('Lateral distance [mm]')
ylabel('Depth [mm]')
axis('image')
colormap(gray(128)) % assign colormap with 128 range
title('Image of cyst phantom (60 dB dynamic range)')

field_end

%%
%
% Calling: [positions, amp] = cyst_phantom (N);
%
% Parameters: N - Number of scatterers in the phantom
%
% Output: positions - Positions of the scatterers.
% amp - amplitude of the scatterers.
%
% Version 1.1, March 22, 2011 by Joergen Arendt Jensen
function [positions, amp] = cyst_phantom (N)
    x_size = 40/1000; % Width of phantom [m]
    y_size = 10/1000; % Transverse width of phantom [m]
    z_size = 50/1000; % Height of phantom [m]
    z_start = 30/1000; % Start of phantom surface [m];
    % Create the general scatterers
    x = (rand (N,1)-0.5)*x_size;
    y = (rand (N,1)-0.5)*y_size;
    z = rand (N,1)*z_size + z_start;
    % Generate the amplitudes with a Gaussian distribution
    amp=randn(N,1);
    % Make the cyst and set the amplitudes to zero inside
    r=5/1000; % Radius of cyst [m]
    xc=0/1000; % Place of cyst [m]
    zc=25/1000+z_start;
    inside = ( ((x-xc).^2 + (z-zc).^2) < r^2);
    amp = amp .* (1-inside);
    % Place the point scatterers in the phantom
    dz=z_size/10;
    for i=N-9:N
    x(i) = -15/1000;
    y(i) = 0;
    z(i) = z_start + (i-N+9)*dz;
    amp(i) = 100;
    end
    % Return the variables
    positions=[x y z];
end

