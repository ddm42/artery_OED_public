% Daniel Michael - ddm42
%
% Purpose: to test coherent compounding ultrasound imaging technique

%% Start Program
clc; clear;
addpath(genpath("G:\My Drive\1_Work-Duke-Research\Artery_Research\artery_OED"))
field_init
seed = 43;

%% Define System Variables
% Set field properties
fs = 100e6; % Sampling frequency [Hz]
c = 1540; % Speed of sound [m/s]
set_field('fs',fs) 
set_field('c',c) 
dz = c/fs/2; % divide by 2 for down-and-back

%% Define Transducers
% Transducer properties
param = getparam('L12-3v');
kerf = param.kerf; % meters
z_focus = param.focus; % meters
N_elements = param.Nelements;
element_height = param.height; % meters
width = param.width; % meters
f0 = param.fc; % Transducer center frequency [Hz]
% bandwidth_pct = param.bandwidth; % 6-dB fractional bandwidth (in %)
    % Currently unused.
lambda=c/f0; % Wave length [m]
focus=[0 0 z_focus]; % Initial focal point [m]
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
receive_aperture = receive_aperture.set_impulse_response(f0,fs);
% Set emission center functions
emit_aperture = emit_aperture.set_excitation_and_impulse(f0,fs);

%% Define Region of Interest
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

%% Define Region of Interest
roi_dims = [receive_aperture.xc_min,receive_aperture.xc_max;...
    receive_aperture.yc_min,receive_aperture.yc_max;...
    .009,.011]; % m
scat_N = 1000;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(scat_N,roi_dims,scat_std,scat_mean,seed);

%% Field II model
% defining imaging technique for Field II model
angles = [-pi/8,0,pi/8];
depth_range = [roi_dims(3,1),roi_dims(3,2)];
img_Tq = imgTq_CoherentCompounding(angles,depth_range,c,fs);

% % defining imaging technique for Field II model
% N_active=64; % number of active elements for each image line
% focus_depth = (roi_dims(3,1)+roi_dims(3,2))/2;
% img_Tq = imgTq_LinearArrayImaging(focus_depth,N_active);

% calculating max_displacement_meters based on frame rate (slow-time), sampling rate (fast-time)
fprf = 1000; % [Hz] : good estimate for frame rate fprf=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
Tprf = 1/fprf; % seconds
k_downsample_precalculated = max(1,floor(fs/2/f0));
fsnew_precalculated = fs/k_downsample_precalculated;
dznew_precalculated = c/fsnew_precalculated/2;
max_displacement_pixels = 1; % desired maximum particle displacement between long time steps
max_displacement_meters = max_displacement_pixels*dznew_precalculated; % meters

% creating time vector
n_slowTimeSteps = 1; 
time = [0,Tprf*n_slowTimeSteps,Tprf]; % time=[t_i,t_f,dt]
times = time(1):time(3):time(2);

% creating Field II model
verbose = true;
field2_mdl = model_Field2(img_Tq,emit_aperture,receive_aperture,roi,times,fs,c,verbose);

%% Mechanics model
shear_wave_frequencies = [0,100,200,300,400];
c_shear = .2; % [m/s]
k_expected = shear_wave_frequencies/c_shear; % [cycles/m] (1/wavelength)

% shear_wave_frequencies = 200; % [cycles/s]
% k_expected = 1000; % [cycles/m] (1/wavelength)
% c_shear = shear_wave_frequencies/k_expected; % [m/s]

mechanics_mdl = model_ConstantWaveSpeed(shear_wave_frequencies,max_displacement_meters,[0 0 0],0);

%% IQ demodulation
fdemod = f0; % fdemod
ham_order = 50; % hamming window order (for LPfilter)
iqdemod_mdl = model_IQdemod(fdemod,fs,ham_order);

%% Autocorrelation
Twin = 1;
Zwin = 12; % make sure this is > max_displacement_pixels
MedFiltFlag = 0;
TemporalFilter = 0;
SpatialMedianFilter = 1;
atcr_mdl = model_Autocorrelation(c,fprf,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);

% %% 2D FFT
% fft_mdl = model_FFT(.010,.0103);
% 
% %% Dispersion Curve
% p = 4;
% dispersion_mdl = model_DispersionCurve(p);

%% SuperModel
submodels = {mechanics_mdl,field2_mdl,iqdemod_mdl,atcr_mdl};%,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.c_shear = c_shear;
experiment_mdl = experiment_mdl.solve(data_in);

% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
field2_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};
% fft_mdl = submodels{5};
% dispersion_mdl = submodels{6};

k_downsample = iqdemod_mdl.data_out.k_downsample;

%% Visualize displacements
delay = .1; % seconds
figure(1)
dsp_obj = mechanics_mdl.data_out.dsp_fcn;
dsp_obj.visualize_time(field2_mdl.positions,field2_mdl.times,delay)

%% Visualize images
figure(2)
DR = 60; % dynamic range (dB)
iqdemod_mdl.visualize_images(field2_mdl.data_out.image_line_locs,field2_mdl.times,delay)

%% View Received Signals between time steps
figure(3)
shift = 3;
iqdemod_mdl.visualize_signals_btwn_timesteps(shift);

%% Visualize velocities
figure(4)
atcr_mdl.visualize_velocities(iqdemod_mdl.data_out.depths, ...
    field2_mdl.data_out.image_line_locs,field2_mdl.times,delay)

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

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end




