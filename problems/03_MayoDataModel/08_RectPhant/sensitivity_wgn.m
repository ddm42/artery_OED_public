% Daniel Michael - ddm42
%
% Purpose: Sensitivity analysis for white Gaussian noise effects
% Compares dispersion curves and velocity spacetime observations across 
% 5 different noise realizations while keeping scatterer distribution constant
clc; clear;

%% Variables
problem_filename = "RectPhant";
N_scat = 500;
k_downsample_desired = 3;
scatterer_seed = 43; % Keep scatterer distribution constant
noise_seeds = 1:25;   % Vary noise realizations
N_seeds = length(noise_seeds);
save_bool = true;

% Noise parameters - choose one of the following modes:
noise_enabled = true;

% Mode 1: SNR-based noise (multi-SNR implementation)
noise_mode = 'snr';       % 'snr' for SNR-based noise
snr_values_db = [5,0,-5,-10];  % SNR values in dB to test

% % Mode 2: Fixed standard deviation noise (new implementation)
% noise_mode = 'fixed_std'; % 'fixed_std' for fixed standard deviation noise
% noise_std = 0.005;        % Fixed noise standard deviation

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
% data_folder = "E:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

%% Create base figure folder
base_figure_folder = fullfile(data_folder,problem_filename,"sensitivity_wgn");
[status,msg,msgID] = mkdir(base_figure_folder);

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
fs_F2 = 100e6; % Sampling frequency [Hz]
c = 1540; % Speed of sound [m/s]
set_field('fs',fs_F2) 
set_field('c',c) 

%% Define Transducers
param = getparam('L7-4p');
kerf = param.kerf;
focus=[0 0 1000];
N_elements = param.Nelements;
element_height = param.height;
width = param.width;
f0 = param.fc;
lambda=c/f0;
no_sub_x = 1;
no_sub_y = 5;

% Generate apertures
emit_aperture = TransducerAperture(xdc_linear_array (N_elements, ...
    width, element_height, kerf, no_sub_x, no_sub_y, focus));
receive_aperture = TransducerAperture(xdc_linear_array (N_elements,...
    width, element_height, kerf, no_sub_x, no_sub_y, focus));

% Set impulse responses
receive_aperture = receive_aperture.set_impulse_response(f0,fs_F2);
emit_aperture = emit_aperture.set_excitation_and_impulse(f0,fs_F2);

%% Define Region of Interest (constant scatterer distribution)
roi_dims = [emit_aperture.xc_min,emit_aperture.xc_max;receive_aperture.yc_min,receive_aperture.yc_max;.025,.02575];
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,scatterer_seed);

%% Image Generation model
N_angles_temp = 3; 
theta_min_temp=-4*pi/180;
theta_max_temp=-theta_min_temp;
angles = linspace(theta_min_temp,theta_max_temp,N_angles_temp);

k_downsample_precalculated = max(1,floor(fs_F2/2/f0));
dz_precalculated = (c/2/fs_F2)*k_downsample_precalculated;
dz_desired = dz_precalculated/k_downsample_desired;
zs = roi_dims(3,1):dz_desired:roi_dims(3,2);

xs_RHS = 0:receive_aperture.dx:(roi_dims(1,2)+receive_aperture.dx);
xs_LHS = flip(-xs_RHS);
xs = [xs_LHS, xs_RHS(2:end)];
xs = xs(xs>=roi_dims(1,1) & xs<=roi_dims(1,2));
fprf = 16000;
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2,fprf);

% Set noise parameters in the imaging technique
imgTq.noise_enabled = noise_enabled;
imgTq.noise_mode = noise_mode;
if strcmp(noise_mode, 'snr')
    imgTq.noise_snr_db = snr_values_db(1);
elseif strcmp(noise_mode, 'fixed_std')
    imgTq.noise_std = noise_std;
end
imgTq.noise_seed = noise_seeds(1); % Will be updated in the loop

% Define frame rate (slow-time)
N_angles_theoretical = N_angles_temp;
f_t = fprf/N_angles_theoretical;
T_t = 1/f_t;

% Define time vector
f_ls_min_desired = 100;
Totaltimeneeded = 1/f_ls_min_desired;
n_slowTimeSteps = (Totaltimeneeded/T_t)+1;
time = [0,T_t*n_slowTimeSteps,T_t];
ts = time(1):time(3):time(2);

% Create Field II model with noise capability
verbose=1;
imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,ts,verbose);

%% IQ demodulation
fdemod = f0;
iqdemod_mdl = model_IQdemod(fdemod);
iqdemod_mdl.filt_order = 6;

%% Autocorrelation
Twin = 2;
Zwin = 6;
MedFiltFlag = 0;
TemporalFilter = 0;
SpatialMedianFilter = 0;
atcr_mdl = model_Autocorrelation(c,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);

%% FFT Model
QuadrantFilter = 1;
z_min_fft = .0251;
z_max_fft = .0256;
x_res_factor = 100;
t_res_factor = 20;
x_mask_lims = [-Inf,0,Inf];
x_mask_vals = [1,0];

fft_mdl = model_NUFFT(z_min_fft,z_max_fft,QuadrantFilter,x_res_factor, ...
                t_res_factor,x_mask_lims,x_mask_vals);

%% Dispersion Model
dispersion_mdl = model_DispersionCurve();
f_range = [100,600]; % Hz

%% Combine supermodels
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);

%% Dataset Prep
fdemod = f0;
velocity_upper_bound = .015; % m/s
dataset = dataset./max(dataset,[],[1 2])*velocity_upper_bound;

% filterMetadataByAmpRatio
Rthr = 0.15; % [ratio]
r_0 = 1; % [cm]
f_0 = 400; % [Hz]
[valid_rows,~] = filterMetadataByAmpRatio(metadata_T.elasVal,metadata_T.viscVal,f_0,r_0,Rthr);
metadata_T = metadata_T(valid_rows,:);
dataset = dataset(:,:,valid_rows);

%% Storage for results (current SNR level only)
N_snr = length(snr_values_db);
dispersion_curves = cell(1, N_seeds);
spacetime_data = cell(1, N_seeds);
kspace_data = cell(1, N_seeds);
f_ls_all = cell(1, N_seeds);
k_ls_all = cell(1, N_seeds);

% Additional storage for detailed analysis
rf_first_timestep = cell(1, N_seeds);  % RF array first time step
rf_slice_x10mm = cell(1, N_seeds);     % RF slice at x=-10mm (z-T matrix)
iq_first_timestep = cell(1, N_seeds);  % IQ array first time step
iq_slice_x10mm = cell(1, N_seeds);     % IQ slice at x=-10mm (z-T matrix)
vm_first_timestep = cell(1, N_seeds);  % Particle velocity first time step

%% Loop through different SNR levels and noise realizations
fprintf('Running sensitivity analysis for %d SNR levels and %d noise realizations...\n', N_snr, N_seeds);
fprintf('SNR values: [%s] dB\n', num2str(snr_values_db));
fprintf('Constant scatterer distribution (seed=%d)\n', scatterer_seed);

% Choose Mayo sample by material parameters (like GenerateRF.m)
mu1 = 20; % kPa - elastic modulus
mu2 = 0.5; % Pa-s - viscosity
sample_indices = find((metadata_T.elasVal == mu1) & (metadata_T.viscVal == mu2));
if isempty(sample_indices)
    error('No samples found with mu1=%g kPa and mu2=%g Pa-s', mu1, mu2);
end
sample_no = sample_indices(1); % Use first matching sample
fprintf('Using sample %d with mu1=%g kPa, mu2=%g Pa-s\n', sample_no, mu1, mu2);

data_in.V = dataset(:,:,sample_no);
data_in.verbose = 0; % Reduce verbosity for batch processing

%% Generate clean (no noise) reference once
fprintf('Generating clean reference (no noise)...\n');
experiment_mdl.submodels{2}.imgTq.noise_enabled = false;
experiment_mdl = experiment_mdl.solve(data_in);

% Extract clean data
imgen_mdl_clean = experiment_mdl.getSubmodel('model_ImageGeneration');
iqdemod_mdl_clean = experiment_mdl.getSubmodel('model_IQdemod');
atcr_mdl_clean = experiment_mdl.getSubmodel('model_Autocorrelation');
fft_mdl_clean = experiment_mdl.getSubmodel('model_NUFFT');
dispersion_mdl_clean = experiment_mdl.getSubmodel('model_DispersionCurve');

% Store clean reference data
clean_data = struct();
clean_data.dispersion_curve = dispersion_mdl_clean.data_out.c_dispersion;
clean_data.spacetime_data = fft_mdl_clean.data_out.vm_spacetime;
clean_data.kspace_data = fft_mdl_clean.data_out.vm_kspace;
clean_data.f_ls = fft_mdl_clean.data_out.f_ls;
clean_data.k_ls = fft_mdl_clean.data_out.k_ls;

% Clean additional data
clean_data.rf_first_timestep = imgen_mdl_clean.data_out.RF(:,:,1);
[~, x_10mm_idx] = min(abs(imgen_mdl_clean.data_out.xs + 0.01));
clean_data.rf_slice_x10mm = squeeze(imgen_mdl_clean.data_out.RF(:,x_10mm_idx,:));
clean_data.iq_first_timestep = iqdemod_mdl_clean.data_out.IQ(:,:,1);
clean_data.iq_slice_x10mm = squeeze(iqdemod_mdl_clean.data_out.IQ(:,x_10mm_idx,:));
clean_data.vm_first_timestep = atcr_mdl_clean.data_out.vm(:,:,1);

for snr_idx = 1:N_snr
    current_snr_db = snr_values_db(snr_idx);
    fprintf('\n=== Processing SNR Level %d/%d: %.1f dB ===\n', snr_idx, N_snr, current_snr_db);

    % Create figure folder for this SNR level
    figure_folder = fullfile(base_figure_folder, sprintf('SNR_%02ddB', current_snr_db));
    [status,msg,msgID] = mkdir(figure_folder);

    % Enable noise for noisy samples
    experiment_mdl.submodels{2}.imgTq.noise_enabled = noise_enabled;
    experiment_mdl.submodels{2}.imgTq.noise_snr_db = current_snr_db;
    
    for seed_idx = 1:N_seeds
        fprintf('Processing noise realization %d/%d (noise_seed=%d, SNR=%.1f dB)...\n', ...
                seed_idx, N_seeds, noise_seeds(seed_idx), current_snr_db);
        
        % Update noise seed in the imaging model
        experiment_mdl.submodels{2}.imgTq.noise_seed = noise_seeds(seed_idx);
        
        % Solve Supermodel
        experiment_mdl = experiment_mdl.solve(data_in);
        
        % Unpack models using getSubmodel method
        imgen_mdl = experiment_mdl.getSubmodel('model_ImageGeneration');
        iqdemod_mdl = experiment_mdl.getSubmodel('model_IQdemod');
        atcr_mdl = experiment_mdl.getSubmodel('model_Autocorrelation');
        fft_mdl = experiment_mdl.getSubmodel('model_FFT');
        dispersion_mdl = experiment_mdl.getSubmodel('model_DispersionCurve');
        
        % Store existing results
        dispersion_curves{seed_idx} = dispersion_mdl.data_out.c_dispersion;
        spacetime_data{seed_idx} = fft_mdl.data_out.vm_spacetime;
        kspace_data{seed_idx} = fft_mdl.data_out.vm_kspace;
        f_ls_all{seed_idx} = fft_mdl.data_out.f_ls;
        k_ls_all{seed_idx} = fft_mdl.data_out.k_ls;

        % Store additional data for detailed analysis
        % RF data: first time step and slice at x=-10mm
        rf_first_timestep{seed_idx} = imgen_mdl.data_out.RF(:,:,1);
        [~, x_10mm_idx] = min(abs(imgen_mdl.data_out.xs + 0.01)); % Find closest to -10mm
        rf_slice_x10mm{seed_idx} = squeeze(imgen_mdl.data_out.RF(:,x_10mm_idx,:));

        % IQ data: first time step and slice at x=-10mm
        iq_first_timestep{seed_idx} = iqdemod_mdl.data_out.IQ(:,:,1);
        iq_slice_x10mm{seed_idx} = squeeze(iqdemod_mdl.data_out.IQ(:,x_10mm_idx,:));

        % Particle velocity: first time step
        vm_first_timestep{seed_idx} = atcr_mdl.data_out.vm(:,:,1);
    end
    
    %% Calculate and display quantitative sensitivity metrics for current SNR
    fprintf('\n=== White Gaussian Noise Sensitivity Analysis Results (SNR=%.1f dB) ===\n', current_snr_db);
    fprintf('Number of noise realizations tested: %d\n', N_seeds);
    fprintf('Noise seeds: [%s]\n', num2str(noise_seeds));
    fprintf('Noise mode: SNR-based, SNR: %.1f dB\n', current_snr_db);
    fprintf('Constant scatterer distribution seed: %d\n', scatterer_seed);
    fprintf('Number of scatterers: %d\n', N_scat);
    
    %% Save data for this SNR level
    snr_results = struct();
    snr_results.snr_db = current_snr_db;
    snr_results.mu1 = mu1;
    snr_results.mu2 = mu2;
    snr_results.dispersion_curves = dispersion_curves;
    snr_results.spacetime_data = spacetime_data;
    snr_results.kspace_data = kspace_data;
    snr_results.f_ls_all = f_ls_all;
    snr_results.k_ls_all = k_ls_all;
    snr_results.noise_seeds = noise_seeds;

    % Save additional data for detailed analysis
    snr_results.rf_first_timestep = rf_first_timestep;
    snr_results.rf_slice_x10mm = rf_slice_x10mm;
    snr_results.iq_first_timestep = iq_first_timestep;
    snr_results.iq_slice_x10mm = iq_slice_x10mm;
    snr_results.vm_first_timestep = vm_first_timestep;
    
    % Save experiment model instance for complete access to all data and axes
    snr_results.experiment_mdl = experiment_mdl;
    
    % Save clean reference data
    snr_results.clean_data = clean_data;

    if save_bool
        save(fullfile(figure_folder, sprintf('sensitivity_results_SNR%02ddB.mat', current_snr_db)), 'snr_results');
    end
    fprintf('Saved results for SNR %.1f dB to %s\n', current_snr_db, fullfile(figure_folder, sprintf('sensitivity_results_SNR%02ddB.mat', current_snr_db)));

end  % End of SNR loop

%% End program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end

fprintf('\nNoise sensitivity analysis complete. Results saved to workspace variables:\n');
fprintf('  dispersion_curves - cell array of dispersion curves\n');
fprintf('  spacetime_data - cell array of spacetime velocity data\n');
fprintf('  kspace_data - cell array of k-space velocity data\n');
fprintf('  f_ls_all - cell array of frequency vectors\n');
fprintf('  k_ls_all - cell array of wavenumber vectors\n');