% Daniel Michael - ddm42
%
% Purpose: to begin the Toy Problem
clc; clear;

%% Variables
problem_filename = "initialMayoData";
N_scat = 30;
k_downsample_desired = 3;
seed = 43;

%% Add Path
% Thinkpad
addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

% % Macbook Air
% addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
% addpath("/Users/ddm42/gitRepos/FieldII/m_files/")
% data_folder = '/Users/ddm42/Library/CloudStorage/GoogleDrive-defensedaniel@gmail.com/My Drive/1_Work-Duke-Research/Artery_Research/data/artery_OED/';

% % iomechlab cluster
% addpath(genpath("/home/ddm42/artery_OED/"))
% addpath("/home/ddm42/FieldII/")
% data_folder = '/data/ddm42/artery_OED/';

% % Gross 20 Windows
% addpath(genpath("C:\Users\ddm42\gitRepos\artery_OED\"))
% addpath("C:\Users\ddm42\gitRepos\FieldII\")
% data_folder = 'U:\ddm42\artery_OED\';

%% Import Mayo Data
data_folder_Mayo = fullfile(data_folder,"ML_Data_2025","a");
data_folder_Mayo = string(data_folder_Mayo{1}(1:end-1));
data_filename_Mayo = "Dataset_5pos_both_small.mat";
load(strcat(data_folder_Mayo,data_filename_Mayo))

% Postprocess Mayo Dataset
[metadata_T,dataset] = MayoData_postprocessing(dataset,profiles,elasVal,viscVal);

% Reduce Dataset
N_MayoData = 10; % size of reduced dataset
rng('default');
rng(seed);
index_ls = datasample(1:size(dataset,3),N_MayoData,'Replace',false);
metadata_T = metadata_T(index_ls,:);
dataset = dataset(:,:,index_ls);
clear elasVal viscVal profiles groups

%% Mechanics model
xs_Mayo = linspace(-.01,.01,size(dataset,1));
fs_t_Mayo = 16e3;
dt_Mayo = 1/fs_t_Mayo;
ts_Mayo = 0:dt_Mayo:dt_Mayo*(size(dataset,2)-1);
mechanics_mdl = model_MayoData(xs_Mayo,ts_Mayo);

%% Start Field II
field_init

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

%% Define Region of Interest (random)
roi_dims = [xs_Mayo(1),xs_Mayo(end);receive_aperture.yc_min,receive_aperture.yc_max;.025,.028]; % m
% N_scat = 50;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Image Generation model
% % define angles
N_angles_temp = 5; 
theta_min_temp=-20*pi/180;
theta_max_temp=-theta_min_temp;
angles = linspace(theta_min_temp,theta_max_temp,N_angles_temp);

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
% fprf = 1000; % [Hz] : good estimate for frame rate fprf=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
fprf = 1200; % causes dispersion curve domain to equal [0,600]Hz like Urban's paper
Tprf = 1/fprf; % seconds

% define time vector
n_slowTimeSteps = 12; 
time = [0,Tprf*n_slowTimeSteps,Tprf]; % time=[t_i,t_f,dt]
times = time(1):time(3):time(2);

% create Field II model
verbose=1;
imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,times,verbose);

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

%% FFT Model
z_min_fft = .026;
z_max_fft = .027;
fft_mdl = model_FFT(z_min_fft,z_max_fft);

%% Dispersion Model
p_dispersion = 4;
dispersion_mdl = model_DispersionCurve(p_dispersion);

%% SuperModel
% scale dataset (particle velocities)
atcr_range_upper_bound = c*fprf/fdemod/8;
dataset = dataset/max(dataset,[],"all")*atcr_range_upper_bound*.8;

% pack models and solve
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.V = dataset(:,:,1); 
data_in.verbose = verbose;
experiment_mdl = experiment_mdl.solve(data_in);

% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};
fft_mdl = submodels{5};
dispersion_mdl = submodels{6};

k_downsample = iqdemod_mdl.data_out.k_downsample;
%% getting info
data_out = experiment_mdl.data_out;
xs = data_out.xs;
zs = data_out.zs;
dx = xs(2)-xs(1);
dz = zs(2)-zs(1);

%% Calculate error
vm = atcr_mdl.data_out.vm;
% vm_t = mechanics_mdl.get_velocities(experiment_mdl.data_out.xs,experiment_mdl.data_out.zs,times);
% vm_t = vm_t(1:size(vm,1),1:size(vm,2));
% rel_err_vm = norm(vm_t+vm,"fro")/norm(vm_t,"fro"); % relative squared error?

%% Visualize displacements
delay = 0.05; % seconds
figure(1)
dsp_obj = mechanics_mdl.data_out.dsp_fcn;
dsp_obj.visualize_time(imgen_mdl.data_out.positions,imgen_mdl.ts,delay)

%% Visualize theoretical velocities
figure(2)
dsp_obj = mechanics_mdl.data_out.dsp_fcn;
dsp_obj.visualize_spacetime(imgen_mdl.data_out.xs,atcr_mdl.data_out.ts)

%% Visualize images
figure(3)
DR = 60; % dynamic range (dB)
iqdemod_mdl.visualize_images(imgen_mdl.data_out.xs,imgen_mdl.ts,delay)

%% View Received Signals between time steps
figure(4)
shift = 0;
iqdemod_mdl.visualize_signals_btwn_timesteps(shift);

%% Visualize velocities
figure(5)
delay=0.05;
atcr_mdl.visualize_velocities(iqdemod_mdl.data_out.zs, ...
    imgen_mdl.data_out.xs,imgen_mdl.ts,delay)
title("Observed Particle Velocities (final timestep)")

%% Visualize spacetime velocities
figure(6)
fft_mdl.visualize_spacetime();
title("Observed Particle Velocities")

%% Visualize kspace velocities
figure(7)
fft_mdl.visualize_kspace();

%% Visualize dispersion curve
figure(8)
dispersion_mdl.visualize_dispersion_curve();

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end
