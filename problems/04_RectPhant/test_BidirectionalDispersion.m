% Daniel Michael - ddm42
%
% Purpose: to begin the Toy Problem
clc; clear;

%% Variables
problem_filename = fullfile("RectPhant","test_BidirectionalDispersion");
N_scat = 2000;
k_downsample_desired = 3;
seed = 43;
data_folder = getDataFolder();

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
% xs_fullwave = mechanics_mdl.xs_fullwave;
roi_dims = [emit_aperture.xc_min,emit_aperture.xc_max;receive_aperture.yc_min,receive_aperture.yc_max;.025,.02575]; % m
% N_scat = 50;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Image Generation model
% % define angles
N_angles_temp = 3; 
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
xs_RHS = 0:receive_aperture.dx:(roi_dims(1,2)+receive_aperture.dx); % RHS of ROI
xs_LHS = flip(-xs_RHS);
xs = [xs_LHS, xs_RHS(2:end)];
xs = xs(xs>=roi_dims(1,1) & xs<=roi_dims(1,2));
fprf = 16000; % [Hz] pulse repetition frequency
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2,fprf);

% define frame rate (slow-time)
% f_t = 1000; % [Hz] : good estimate for frame rate f_t=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
N_angles_theoretical = N_angles_temp;
f_t = fprf/N_angles_theoretical; % slow-time frequency if there were 4 plane wave angles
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

%% IQ demodulation
fdemod = f0; % fdemod
iqdemod_mdl = model_IQdemod(fdemod);
iqdemod_mdl.filt_order = 6;

%% Autocorrelation
Twin = 2;
Zwin = 6; % make sure this is > max_displacement_pixels
MedFiltFlag = 0;
TemporalFilter = 0;
SpatialMedianFilter = 0;
atcr_mdl = model_Autocorrelation(c,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);

%% FFT Models
z_min_fft = .0251;
z_max_fft = .0256;
x_res_factor = 100; % factor used to increase spectrum resolution
t_res_factor = 20; % factor used to increase spectrum resolution
inner_bound_mag = 0;

% left motion
QuadrantFilter = 1;
x_mask_lims = [-Inf,-inner_bound_mag,Inf];
x_mask_vals = [1,0];
fft_mdlL = model_NUFFT(z_min_fft,z_max_fft,QuadrantFilter,x_res_factor, ...
                t_res_factor,x_mask_lims,x_mask_vals);

% right motion
QuadrantFilter = 2;
x_mask_lims = [-Inf,inner_bound_mag,Inf];
x_mask_vals = [0,1];
fft_mdlR = model_NUFFT(z_min_fft,z_max_fft,QuadrantFilter,x_res_factor, ...
                t_res_factor,x_mask_lims,x_mask_vals);

%% Dispersion Models
dspn_mdlL = model_DispersionMax();
dspn_mdlR = model_DispersionMax();
f_range = [100,600]; % Hz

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
% choose Mayo sample
mu1 = 25; % kPa - elastic modulus
mu2 = 0; % Pa-s - viscosity
sample_indices = find((metadata_T.elasVal == mu1) & (metadata_T.viscVal == mu2));
if isempty(sample_indices)
    error('No samples found with mu1=%g kPa and mu2=%g Pa-s', mu1, mu2);
end
sample_no = sample_indices(1); % Use first matching sample

% pack models and solve
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdlL,dspn_mdlL,fft_mdlR,dspn_mdlR};
experiment_mdl = model_SuperModel(submodels);
data_in.V = dataset(:,:,sample_no); 
data_in.verbose = verbose;
experiment_mdl = experiment_mdl.solve(data_in);

% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};
fft_mdlL = submodels{5};
dspn_mdlL = submodels{6};
fft_mdlR = submodels{7};
dspn_mdlR = submodels{8};

k_downsample = iqdemod_mdl.data_out.k_downsample;
%% getting info
data_out = experiment_mdl.data_out;

%% Calculate error
vm = atcr_mdl.data_out.vm;
% vm_t = mechanics_mdl.get_velocities(experiment_mdl.data_out.rf_xs,experiment_mdl.data_out.rf_zs,times);
% vm_t = vm_t(1:size(vm,1),1:size(vm,2));
% rel_err_vm = norm(vm_t+vm,"fro")/norm(vm_t,"fro"); % relative squared error?

%% Visualize displacements
delay = 0.01; % seconds
figure(1)
dsp_obj = mechanics_mdl.data_out.dsp_fcn;
dsp_obj.visualize_time(imgen_mdl.data_out.positions,imgen_mdl.ts,delay)

%% Visualize theoretical velocities
figure(2)
dsp_obj = mechanics_mdl.data_out.dsp_fcn;
dsp_obj.visualize_spacetime(imgen_mdl.data_out.rf_xs,atcr_mdl.data_out.atcr_ts)

%% Visualize images
figure(3)
DR = 60; % dynamic range (dB)
log_scale_bool = 0;
iqdemod_mdl.visualize_images(delay,log_scale_bool)

%% View Received Signals between time steps
figure(4)
shift = 0;
iqdemod_mdl.visualize_signals_btwn_timesteps(shift);

%% Visualize velocities
figure(5)
atcr_mdl.visualize_velocities(delay)
title("Observed Particle Velocities (final timestep)")

%% Visualize spacetime velocities
figure(6)
fft_mdlL.visualize_spacetime();
title("Observed Particle Velocities")

%% Visualize kspace velocities
figure(7)
fft_mdlL.visualize_kspace();

%% Visualize dispersion curve
figure(8)
dspn_mdlL.visualize_dispersion_curve();
hold on

% calculate theoretical dispersion curve
[c_p,~,f_ls,~] = getTheoreticalDispersion(experiment_mdl,dataset(:,:,sample_no),f_range);

% plot theoretical dispersion curve
plot(f_ls,c_p)
title("Dispersion Curve")
ylim([1 10])
xlim(f_range)
legend('estimated','theoretical')
hold off

%% Visualize kspace velocities
figure(9)
fft_mdlR.visualize_kspace();

%% Visualize dispersion curve
figure(10)
dspn_mdlR.visualize_dispersion_curve();
hold on

% calculate theoretical dispersion curve
[c_p,~,f_ls,~] = getTheoreticalDispersion(experiment_mdl,dataset(:,:,sample_no),f_range);

% plot theoretical dispersion curve
plot(f_ls,c_p)
title("Dispersion Curve")
ylim([1 10])
xlim(f_range)
legend('estimated','theoretical')
hold off

%% Generate Mayo-style plots using pre-computed bidirectional data
k_range = [0,300];
makeMayoPlots(experiment_mdl, 11, f_range, k_range);

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end
