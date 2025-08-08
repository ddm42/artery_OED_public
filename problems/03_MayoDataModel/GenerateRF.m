% Daniel Michael - ddm42
%
% Purpose: to generate Q for the OED problem
clc; clear;

%% Variables
problem_filename = "MayoDataOED";
N_scat = 1000;
k_downsample_desired = 3;
seed = 43;
save_bool = true;

%% Add Path
% Thinkpad
% addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
% addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
% data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

% % Macbook Air
% addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
% addpath("/Users/ddm42/gitRepos/FieldII/m_files/")
% data_folder = '/Users/ddm42/Library/CloudStorage/GoogleDrive-defensedaniel@gmail.com/My Drive/1_Work-Duke-Research/Artery_Research/data/artery_OED/';

% % iomechlab cluster
addpath(genpath("/home/ddm42/artery_OED/"))
addpath("/home/ddm42/FieldII/")
data_folder = '/data/ddm42/artery_OED/';

% % Gross 20 Windows
% addpath(genpath("C:\Users\ddm42\gitRepos\artery_OED\"))
% addpath("C:\Users\ddm42\gitRepos\FieldII\")
% data_folder = "E:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

%% Import Mayo Data
data_folder_Mayo = fullfile(data_folder,"ML_Data_2025","a");
data_folder_Mayo = string(data_folder_Mayo{1}(1:end-1));
data_filename_Mayo = "Dataset_5pos_both_small_controls.mat";
MC_struct = load(fullfile(data_folder_Mayo,data_filename_Mayo));

% Postprocess Mayo Dataset
[metadata_T,dataset] = MayoData_postprocessing(MC_struct.dataset,MC_struct.profiles,MC_struct.elasVal,MC_struct.viscVal);
clear MC_struct

%% Mechanics model
xs_Mayo = linspace(0,.02,size(dataset,1));
fs_t_Mayo = 16e3;
dt_Mayo = 1/fs_t_Mayo;
ts_Mayo = 0:dt_Mayo:dt_Mayo*(size(dataset,2)-1);
mechanics_mdl = model_MayoData_fullwave(xs_Mayo,ts_Mayo);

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
param = getparam('L7-4p');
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
% roi_dims = [xs_Mayo(1),xs_Mayo(end);receive_aperture.yc_min,receive_aperture.yc_max;.025,.02575]; % m
roi_dims = [-.0085,.0085;receive_aperture.yc_min,receive_aperture.yc_max;.025,.02575]; % m
% N_scat = 50;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Image Generation model
% % define angles
N_angles_temp = 1; 
theta_min_temp=-4*pi/180;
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
fprf = 16000; % [Hz] pulse repetition frequency
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2,fprf);

% define frame rate (slow-time)
% f_t = 1000; % [Hz] : good estimate for frame rate f_t=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
N_angles_prf = 4;
f_t = fprf/N_angles_prf; % slow-time frequency if there were 4 plane wave angles
T_t = 1/f_t; % seconds

% define time vector
f_ls_min_desired = 100; %Hz
Totaltimeneeded = 1/f_ls_min_desired; % s
n_slowTimeSteps = (Totaltimeneeded/T_t)+1; % max(ts_Mayo)=.0187 seconds 
time = [0,T_t*n_slowTimeSteps,T_t]; % time=[t_i,t_f,dt]
ts = time(1):time(3):time(2);

% create Field II model
verbose=1;
imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,ts,verbose);

%% Dataset Prep
% scale dataset (particle velocities)
fdemod = f0;
atcr_range_upper_bound = c*f_t/fdemod/8; % computed for reference
velocity_upper_bound = .015; % m/s
dataset = dataset./max(dataset,[],[1 2])*velocity_upper_bound;

% filterMetadataByAmpRatio
Rthr = 0.15; % [ratio]
r_0 = 1; % [cm]
f_0 = 400; % [Hz]
[valid_rows,~] = filterMetadataByAmpRatio(metadata_T.elasVal,metadata_T.viscVal,f_0,r_0,Rthr);
metadata_T = metadata_T(valid_rows,:);
dataset = dataset(:,:,valid_rows);

%% SuperModel
% pack models and solve
submodels = {mechanics_mdl,imgen_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.V = dataset(:,:,1); 
data_in.verbose = verbose;
experiment_mdl = experiment_mdl.solve(data_in);

% unpack models
data_out = experiment_mdl.data_out;
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};

%% Generate RF_ijl
% define seeds_ROI (same seeds for all prior samples
rng("default")
rng("shuffle")
N_psi = 5; % now refers to number of Gaussian noise samples
% psi_seeds = randi(intmax,N_psi,1);
ARFx_bounds = -.0085+[-.0015,.0015]; % -.0085 is ground truth ARF location
ARFxs = ARFx_bounds(1) + (ARFx_bounds(2)-ARFx_bounds(1)) .* rand(N_psi,1);

% randomly choose prior samples (mu)
rng("default")
rng(seed)
N_mu = 1; % size of reduced dataset
% p_ls = datasample(1:size(dataset,3),N_mu,'Replace',false);

% non-randomly choose prior sample
mu1 = 20; % kPa
mu2 = 3; % Pa-s
p_ls = find((metadata_T.elasVal == mu1) & (metadata_T.viscVal == mu2));
metadata_T = metadata_T(p_ls,:);
dataset = dataset(:,:,p_ls); % velocity data from Mayo Clinic

% define angles 
N_theta = 31; % number of angles
theta_min=-15*pi/180;
theta_max=-theta_min;
angles = linspace(theta_min,theta_max,N_theta);

% solve OED problem
rng("default")
rng(seed)
[RF,experimental_modelA] = generate_RF_ijl(ARFxs,dataset,angles,mechanics_mdl,imgen_mdl);

%% Saving Workspace
if save_bool
    dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    var_filename = sprintf('%s_RF_ijl_%.0f_%.0f_%.0f_%s.mat',problem_filename,N_mu,N_psi,N_theta,dateTimeString);
    save(fullfile(data_folder,problem_filename,var_filename))
end


%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end
