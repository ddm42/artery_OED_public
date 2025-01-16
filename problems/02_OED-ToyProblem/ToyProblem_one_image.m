% Daniel Michael - ddm42
%
% Purpose: to begin the Toy Problem
clc; clear;

%% Variables
k_downsample_desired = 3;
N_angles = 2; % Urban said to use an odd number of angles to remove that center streak in the image because you would include the zero angle.
N_scat = 750;
theta_min=-20*pi/180; % Urban said to use angles max between 15 and 30 degrees. Anything more than that results in artifacts.
theta_max=-theta_min;
velocity = .01; % m/s
% 1e-1 m/s is about the magnitude that gives a shift of one pixel in the
% image depth direction, which is the minimum velocity we can measure. This
% is dependent on fprf.

%% Add Path
addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
% addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
% addpath("/Users/ddm42/gitRepos/FieldII/m_files/")

%% Start Field II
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
% N_elements = param.Nelements; %<------------------------------------CHANGE?
N_elements = 41;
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

%% Define Region of Interest (random)
roi_dims = [-.0015,.0015;receive_aperture.yc_min,receive_aperture.yc_max;.025,.028]; % m
% N_scat = 50;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Image Generation model
% % define angles
% N_angles = 2; 
% theta_min=-20*pi/180;
% theta_max=-theta_min;
angles = linspace(theta_min,theta_max,N_angles);

% define zs
% k_downsample_desired = 2; % check if this was the final k_downsample
k_downsample_precalculated = max(1,floor(fs_F2/2/f0));
dz_precalculated = (c/2/fs_F2)*k_downsample_precalculated;
dz_desired = dz_precalculated/k_downsample_desired;
zs = roi_dims(3,1):dz_desired:roi_dims(3,2);

% define xs
% xs = linspace(receive_aperture.xc_min,receive_aperture.xc_max,receive_aperture.no_ele);
% xs = 0;
xs = linspace(receive_aperture.xc_min,receive_aperture.xc_max,receive_aperture.no_ele);
xs = xs(xs>=roi_dims(1,1) & xs<=roi_dims(1,2));
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2);

% define frame rate (slow-time)
fprf = 1000; % [Hz] : good estimate for frame rate fprf=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
Tprf = 1/fprf; % seconds

% define time vector
n_slowTimeSteps = 1; 
time = [0,Tprf*n_slowTimeSteps,Tprf]; % time=[t_i,t_f,dt]
times = time(1):time(3):time(2);

% create Field II model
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
SpatialMedianFilter = 0;
atcr_mdl = model_Autocorrelation(c,fprf,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);

%% SuperModel
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl};%,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.dsp_fcn = dsp_fcn; 
experiment_mdl = experiment_mdl.solve(data_in);

% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};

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
shift = 0;
iqdemod_mdl.visualize_signals_btwn_timesteps(shift);

%% Visualize velocities
figure(4)
delay=0;
atcr_mdl.visualize_velocities(iqdemod_mdl.data_out.zs, ...
    imgen_mdl.data_out.xs,imgen_mdl.times,delay)
title(sprintf("trueVel=%.2e [m/s];relativeError=%.3f",velocity,rel_err_vm))

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end
