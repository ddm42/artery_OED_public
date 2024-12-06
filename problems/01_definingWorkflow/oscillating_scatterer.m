% Daniel Michael
%
%% oscillating_scatterer

% Example of use of the new Field II program running under Matlab
%
% This example shows how a linear array B-mode system scans an image
%
% This script assumes that the field_init procedure has been called
%
% Example by Joergen Arendt Jensen, Version 2.0, March 22, 2011.
% Generate the transducer apertures for send and receive

field_init

% Set field properties
fs = 100e6; % Sampling frequency [Hz]
c = 1540; % Speed of sound [m/s]
set_field('fs',fs) 
set_field('c',c) 

% Transducer properties
f0=3e6; % Transducer center frequency [Hz]
lambda=c/f0; % Wave length [m]
width=lambda; % Width of element
element_height=5/1000; % Height of element [m]
kerf=width/20; % Kerf [m]
focus=[0 0 50]/1000; % Fixed focal point [m]
N_elements=3; % Number of elements in the transducer
N_active=64; % Active elements in the transducer

% Generate aperture for emission
emit_aperture = xdc_linear_array (N_elements, ...
    width, element_height, kerf, 1, 5, focus);
% Generate aperture for reception
receive_aperture = xdc_linear_array (N_elements,...
    width, element_height, kerf, 1, 5, focus);

% Create impulse responses
impulse_response=sin(2*pi*f0*(0:1/fs:2/f0));
impulse_response=impulse_response.*...
    hanning(max(size(impulse_response)))';
% Set emission impulse response
xdc_impulse (emit_aperture, impulse_response); 
% Set reception impulse response
xdc_impulse (receive_aperture, impulse_response); 

% Create excitation function
excitation=sin(2*pi*f0*(0:1/fs:2/f0));
% Set emission excitation
xdc_excitation (emit_aperture, excitation); 

% Defining scatterer motion
f_z = 100; % Hz
z_0 = 25/1000; % meters
z_a = 10/1000; % meters; amplitude of oscillation
z_t = oscillating_point(0,f_z,z_a,z_0); % initial position of z


% Do linear array imaging to calculate position at each time step
% no_lines=1; % Number of A-lines in image
z_focus=z_0;
t_f = 5/f_z; % seconds
f_r = 1000; % Hz
dt = 1/f_r; % dt (seconds)
N_t = t_f/dt+1;
timesteps = linspace(0,t_f,N_t);

% Pre-allocate some storage
image_data=zeros(1,N_t);
times = zeros(1,N_t);
% Scatterer Strength
scat_amplitudes = 100;
% Find position for imaging
x=0;
% Set the focus for this direction
xdc_center_focus (emit_aperture, [x 0 0]);
xdc_focus (emit_aperture, 0, [x 0 z_focus]);
xdc_center_focus (receive_aperture, [x 0 0]);
xdc_focus (receive_aperture, 0, [x 0 z_focus]);
for i=1:N_t
    i
    t_i = timesteps(i);
    z = oscillating_point(t_i,f_z,z_a,z_0);
    scat_positions = [0 0 z];
    % Calculate the received response
    [v, t1]=calc_scat(emit_aperture, receive_aperture,...
        scat_positions, scat_amplitudes);
    % Store the result
    image_data(1:max(size(v)),i)=v;
    times(i) = t1; % first time for each image line
end
% figure 
% plot(v)

% Postprocessing
% Adjust the data in time and display it as
% a gray scale image
min_sample=min(times)*fs; % first nonzero sample 
env = zeros(min_sample+size(image_data,2),N_t);
for i=1:N_t
    rf_env=abs(hilbert([zeros(round(times(i)*fs-min_sample),1);...
        image_data(:,i)])); % Hilbert(xr) --> xr + HT(xr)j
    env(1:size(rf_env,1),i)=rf_env;
end

% make logarithmic compression to a 60 dB dynamic range
% with proper units on the axis
env_dB=20*log10(env); % logarithmic compression for dB. No reference...
% needed because it will be shifted and scaled for image.
env_dB=env_dB-max(max(env_dB)); % all values become negative here
env_dB=env_dB+60; % then they only show the top 60 dB as not black
env_gray=env_dB/60*127; % scaling to the range of the colormap gray(128)

% creating axis ranges
depth=((0:size(env,1)-1)+min_sample)/fs*c/2; % image y-axis

%% creating image
figure(4)
image(timesteps*1000, depth*1000, env_gray)
xlabel('Time [ms]')
ylabel('Depth [mm]')
axis('image')
colormap(gray(128)) % assign colormap with 128 range
title('Image of oscillating scatterer (60 dB dynamic range)')

% % Unitless Plot
% figure(5)
% image(timesteps/max(timesteps), depth/max(depth), env_gray)
% xlabel('Time/max(Time)')
% ylabel('Depth/max(Depth)')
% axis('image')
% colormap(gray(128)) % assign colormap with 128 range
% title('Image of oscillating scatterer (60 dB dynamic range)')

%% Position vs Time
[~,max_idx] = max(env_gray);
positions = zeros(N_t,1);
for j = 1:N_t
    positions(j) = depth(max_idx(j)); % m
end
figure(6)
plot(timesteps*1000,positions*1000)
xlabel('Time [ms]')
ylabel('Depth [mm]')
title('Positions of oscillating scatterer')


%% Velocity vs Time
velocities = zeros(N_t-1,1);
for j = 1:N_t-1
    velocities(j) = (positions(j+1)-positions(j))/dt;
end
figure(7)
plot(timesteps(1,1:N_t-1)*1000,velocities*1000)
xlabel('Time [ms]')
ylabel('Velocity [mm/s]')
title('Velocities of oscillating scatterer')

%% Close out
% Free space for apertures
xdc_free (emit_aperture)
xdc_free (receive_aperture)

% End C Program
field_end

%%
%
% Calling: [position, amp] = oscillating_point(t,f,z_a,z_0);
%
% Parameters: t - time
%
% Output: position - Position of the point scatterer.
% amp - amplitude of the scatterer.
%
% Version 1.1, March 22, 2011 by Joergen Arendt Jensen
function z = oscillating_point(t,f,z_a,z_0)
    z = z_0 + z_a*sin(2*pi*f*t);
end