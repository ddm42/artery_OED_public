% Daniel Michael - ddm42
%
% Purpose: to test coherent compounding ultrasound imaging technique

%% Start Program
clc; clear;
addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
% addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
% addpath("/Users/ddm42/gitRepos/FieldII/m_files/")

% k_downsample_desired = 3;
velocity = .01; % m/s
N_angles = 12; % Urban said to use an odd number of angles to remove that center streak in the image because you would include the zero angle.
N_scat = 200;
theta_min=-pi/8; % Urban said to use angles max between 15 and 30 degrees. Anything more than that results in artifacts.
theta_max=pi/8;

field_init
seed = 43;

%% Define System Variables
% Set field properties
fs_F2 = 100e6; % Sampling frequency [Hz]
c = 1540; % Speed of sound [m/s]
set_field('fs',fs_F2) 
set_field('c',c) 

%% Define Transducers
% Transducer properties
param = getparam('L12-3v');
kerf = param.kerf; % meters
% z_focus = param.focus; % meters
focus=[0 0 1000]; % Initial focal point [m] <--------- What is the maximum depth for xdc_linear_array?
N_elements = param.Nelements; %<------------------------------------CHANGE?
element_height = param.height; % meters
width = param.width; % meters
f0 = param.fc; % Transducer center frequency [Hz]
% bandwidth_pct = param.bandwidth; % 6-dB fractional bandwidth (in %)
    % Currently unused.
lambda=c/f0; % Wave length [m]
no_sub_x = 1; % mathematical subdivisions per physical element
no_sub_y = 5; % mathematical subdivisions per physical element

% Generate aperture for emission
emit_aperture = TransducerAperture(xdc_linear_array (N_elements, ...
    width, element_height, kerf, no_sub_x, no_sub_y, focus));
    % Automatically centered at x=0,y=0. And the array is flat (z=0).

% Generate aperture for reception
receive_aperture = TransducerAperture(xdc_linear_array (N_elements,...
    width, element_height, kerf, no_sub_x, no_sub_y, focus));

% Set reception center frequency
receive_aperture = receive_aperture.set_impulse_response(f0,fs_F2);
% Set emission center functions
emit_aperture = emit_aperture.set_excitation_and_impulse(f0,fs_F2);

%% Define Region of Interest (Cyst)
% roi_dims = [receive_aperture.xc_min,receive_aperture.xc_max;... % consider changing the width of the image
%     receive_aperture.yc_min,receive_aperture.yc_max;...
%     .01,.04]; % m
% N_scat = 10000;
% cyst_radius=.005; % m
% [positions, amplitudes] = cyst_phantom(N_scat,roi_dims,cyst_radius);
% 
% roi = roi_UserDefined(positions,amplitudes,roi_dims);

% %% Define Region of Interest (Single Scatterer)
% roi_dims = [receive_aperture.xc_min,receive_aperture.xc_max;... % consider changing the width of the image
%     receive_aperture.yc_min,receive_aperture.yc_max;...
%     .01,.04]; % m
% 
% positions = [0 0 .025];
% amplitudes = 100;
% % positions = [0 0 .025; 0 0 .015];
% % amplitudes = [100 100]';
% roi = roi_UserDefined(positions,amplitudes,roi_dims);

%% Define Region of Interest (User defined)
% scat_depth = .010; % m
% scat_N = receive_aperture.no_ele;
% xmin = receive_aperture.xc_min;
% xmax = receive_aperture.xc_max;
% x = linspace(xmin,xmax,scat_N)';
% y = zeros(scat_N,1);
% z = scat_depth*ones(scat_N,1);
% positions = [x,y,z];
% amplitudes = ones(scat_N,1);
% zmin = scat_depth-0.001;
% zmax = scat_depth+0.001;
% roi_dims = [xmin,xmax;0,0;zmin,zmax];
% 
% roi = roi_UserDefined(positions,amplitudes,roi_dims);

% Define Region of Interest (random)
roi_dims = [receive_aperture.xc_min,receive_aperture.xc_max;...
    receive_aperture.yc_min,receive_aperture.yc_max;...
    .01,.04]; % m
% N_scat = 200;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Image Generation model
% defining imaging technique for Field II model
% angles = [-pi/8,0,pi/8];
% N_angles = 12;
angles = linspace(theta_min,theta_max,N_angles);

k_downsample_desired = 2; % check if this was the final k_downsample
k_downsample_precalculated = max(1,floor(fs_F2/2/f0));
dz_precalculated = (c/2/fs_F2)*k_downsample_precalculated;
dz_desired = dz_precalculated/k_downsample_desired;
zs = roi_dims(3,1):dz_desired:roi_dims(3,2);
% dz_predownsample=(c/2/fs_F2);
% dz_d=2*7.7e-6;
% zs = roi_dims(3,1):dz_d:roi_dims(3,2);

xs = linspace(receive_aperture.xc_min,receive_aperture.xc_max,receive_aperture.no_ele);
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2);

% % defining imaging technique for Field II model
% N_active=64; % number of active elements for each image line
% focus_depth = (roi_dims(3,1)+roi_dims(3,2))/2;
% img_Tq = imgTq_LinearArrayImaging(focus_depth,N_active);

% calculating max_displacement_meters based on frame rate (slow-time), sampling rate (fast-time)
fprf = 1000; % [Hz] : good estimate for frame rate fprf=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
Tprf = 1/fprf; % seconds
% k_downsample_precalculated = max(1,floor(fs_F2/2/f0));
% fsnew_precalculated = fs_F2/k_downsample_precalculated;
% dznew_precalculated = c/fsnew_precalculated/2;
% max_displacement_pixels = 1; % desired maximum particle displacement between long time steps
% max_displacement_meters = max_displacement_pixels*dznew_precalculated; % meters

% creating time vector
n_slowTimeSteps = 1; 
time = [0,Tprf*n_slowTimeSteps,Tprf]; % time=[t_i,t_f,dt]
times = time(1):time(3):time(2);

% creating Field II model
verbose = true;
imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,times,verbose);

%% Mechanics model
mechanics_mdl = model_dsp();
dsp_fcn = dsp_ConstantVelocity(velocity);

%% IQ demodulation
fdemod = f0; % fdemod
iqdemod_mdl = model_IQdemod(fdemod);

%% Autocorrelation
Twin = 1;
Zwin = 12; % make sure this is > max_displacement_pixels
MedFiltFlag = 0;
TemporalFilter = 0;
SpatialMedianFilter = 1;
atcr_mdl = model_Autocorrelation(c,fprf,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);

%% 2D FFT
% fft_mdl = model_FFT(.010,.0103);

%% Dispersion Curve
% p = 4;
% dispersion_mdl = model_DispersionCurve(p);

%% SuperModel
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl};%,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.dsp_fcn = dsp_fcn; % <---------------------------- The velocity [m/s]
% 1e-1 m/s is about the magnitude that gives a shift of one pixel in the
% image depth direction, which is the minimum velocity we can measure. This
% is dependent on fprf.
experiment_mdl = experiment_mdl.solve(data_in);

% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};
% fft_mdl = submodels{5};
% dispersion_mdl = submodels{6};

k_downsample = iqdemod_mdl.data_out.k_downsample;

%% Calculate error
vm = atcr_mdl.data_out.vm;
vm_t = mechanics_mdl.get_velocities(experiment_mdl.data_out.xs,experiment_mdl.data_out.zs,times);
vm_t = vm_t(1:size(vm,1),1:size(vm,2));
rel_err_vm = norm(vm_t+vm,"fro")/norm(vm_t,"fro"); % relative squared error?

%% Visualize displacements
delay = 0.5; % seconds
figure(1)
dsp_obj = mechanics_mdl.data_out.dsp_fcn;
dsp_obj.visualize_time(imgen_mdl.data_out.positions,imgen_mdl.times,delay)

%% Visualize images
figure(2)
DR = 60; % dynamic range (dB)
iqdemod_mdl.visualize_images(imgen_mdl.data_out.xs,imgen_mdl.times,delay)

%% View Received Signals between time steps
figure(3)
shift = 3;
iqdemod_mdl.visualize_signals_btwn_timesteps(shift);

%% Visualize velocities
figure(4)
% % figure(ii)
delay=0;
atcr_mdl.visualize_velocities(iqdemod_mdl.data_out.zs, ...
    imgen_mdl.data_out.xs,imgen_mdl.times,delay)
title(sprintf("trueVel=%.2e [m/s];relativeError=%.3f",velocity,rel_err_vm))

% %% Visualize FFT
% figure(5)
% fft_mdl.visualize_spacetime()
% 
% %% Visualize kSpace
% figure(6)
% fft_mdl.visualize_kspace()
% fs_t = fft_mdl.data_out.fs_t;
% fs_x = fft_mdl.data_out.fs_x;
% 
% %% Visualize Dispersion Curve
% figure(7)
% dispersion_mdl.visualize_dispersion_curve()

%% Spectrum of Image Lines (to compare with fdemod) - source of velocity error
% line_no = 99;
% dz_temp = imgen_mdl.data_out.zs(2)-imgen_mdl.data_out.zs(1);
% fs_zHz = c/2/dz_temp;
% 
% figure(10)
% sinewave = sin(2*pi*f0*(1/fs_zHz:1/fs_zHz:8/f0));
% s_fft = fft(sinewave);
% L3 = length(s_fft);
% plot(fs_zHz/L3*(-floor(L3/2):ceil(L3/2-1)),abs(fftshift(s_fft)),"LineWidth",2)
% title(sprintf("sinewave: Spectrum f_{sine}=%.3e Hz",f0))
% xlabel("f (Hz)")
% ylabel("|fft(X)|")
% 
% figure(9)
% RF = imgen_mdl.data_out.RF(:,line_no,1);
% RF_fft = fft(RF);
% L2 = length(RF_fft);
% plot(fs_zHz/L2*(-L2/2:L2/2-1),abs(fftshift(RF_fft)),"LineWidth",2)
% title("RF: Complex Magnitude of fft Spectrum")
% xlabel("f (Hz)")
% ylabel("|fft(X)|")
% 
% figure(8)
% IQ = iqdemod_mdl.data_out.IQ(:,line_no,1);
% IQ_fft = fft(IQ);
% L = length(IQ_fft);
% plot((fs_zHz/k_downsample)/L*(-L/2:L/2-1),abs(fftshift(IQ_fft)),"LineWidth",2)
% title("IQ: Complex Magnitude of fft Spectrum")
% xlabel("f (Hz)")
% ylabel("|fft(X)|")

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end

%%
function [positions, amp2] = cyst_phantom(N_scat,roi_dims,cyst_radius)
    x_size = roi_dims(1,2)-roi_dims(1,1); % Width of phantom [m]
    y_size = roi_dims(2,2)-roi_dims(2,1); % Transverse width of phantom [m]
    z_size = roi_dims(3,2)-roi_dims(3,1); % Height of phantom [m]
    z_start = roi_dims(3,1); % Start of phantom surface [m];
    % Create the general scatterers
    x = (rand (N_scat,1)-0.5)*x_size;
    y = (rand (N_scat,1)-0.5)*y_size;
    z = rand (N_scat,1)*z_size + z_start;
    % Generate the amplitudes with a Gaussian distribution
    amp=ones(N_scat,1);
    % Make the cyst 
    r=cyst_radius; % Radius of cyst [m]
    xc=mean(roi_dims(1,:)); % Place of cyst [m]
    zc=mean(roi_dims(3,:));
    inside_bool = ( ((x-xc).^2 + (z-zc).^2) < r^2);

    % remove scatterers inside
    x2 = x(inside_bool);
    y2 = y(inside_bool);
    z2 = z(inside_bool);
    amp2 = amp(inside_bool);

%     % Place the point scatterers in the phantom
%     dz=z_size/10;
%     for i=N_scat-9:N_scat
%     x(i) = -15/1000;
%     y(i) = 0;
%     z(i) = z_start + (i-N_scat+9)*dz;
%     amp(i) = 100;
%     end
    % Return the variables
    positions=[x2 y2 z2];
end