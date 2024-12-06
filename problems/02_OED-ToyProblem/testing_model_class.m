% Daniel Michael - ddm0042
%
% Purpose: to test model class by running solve with a SuperModel object

%% Start Program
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
roi_dims = [receive_aperture.xc_min,receive_aperture.xc_max;...
    receive_aperture.yc_min,receive_aperture.yc_max;...
    30/1000,40/1000]; % m
scat_N = 10;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(scat_N,roi_dims,scat_std,scat_mean,seed);

%% Displacement Class
mechanics_mdl = model_proportionalVelocity(1e-3);

%% Generate Images
N_active=64; % number of active elements for each image line
focus_depth = (roi_dims(3,1)+roi_dims(3,2))/2;
img_Tq = imgTq_LinearArrayImaging(focus_depth,N_active);
% Tprf = 1/4; % seconds
% fprf = 1/Tprf; Hz
z_shift = 1; % particle displacement between long time steps
velocity = 1e-3;
fprf = velocity/dz/6/z_shift; % Hz ---- dz_post_downsample=dz*k_downsample
Tprf = 1/fprf; % slow-time period (seconds)
n_slowTimeSteps = 2; 
time = [0,Tprf*n_slowTimeSteps,Tprf]; % time=[t_i,t_f,dt]
times = time(1):time(3):time(2);
verbose = true;
field2_mdl = model_Field2(img_Tq,emit_aperture,receive_aperture,roi,times,fs,c,verbose);

%% IQ demodulation
fdemod = f0; % fdemod
ham_order = 50; % hamming window order (for LPfilter)
iqdemod_mdl = model_IQdemod(fdemod,fs,ham_order);

%% Autocorrelation
Twin = 1;
Zwin = 10;
MedFiltFlag = 0;
TemporalFilter = 0;
SpatialMedianFilter = 1;
atcr_mdl = model_Autocorrelation(c,fprf,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);

%% SuperModel
submodels = {mechanics_mdl,field2_mdl,iqdemod_mdl,atcr_mdl};
experiment_mdl = model_SuperModel(submodels);
experiment_mdl = experiment_mdl.solve(1);

% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
field2_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};

%% Visualize displacements
figure(1)
dsp_obj = mechanics_mdl.data_out;
dsp_obj.visualize_time(field2_mdl.positions,field2_mdl.times)

%% Visualize images
figure(2)
DR = 60; % dynamic range (dB)
iqdemod_mdl.visualize_images(field2_mdl.data_out.image_line_locs,field2_mdl.times,DR)

%% View Received Signals between time steps
figure(3)
shift = 3;
iqdemod_mdl.visualize_signals_btwn_timesteps(shift);

%% Visualize velocities
figure(4)
atcr_mdl.visualize_velocities(iqdemod_mdl.data_out.depths, ...
    field2_mdl.data_out.image_line_locs,field2_mdl.times)

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end




