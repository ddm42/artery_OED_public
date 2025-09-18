% Daniel Michael - ddm42
%
% Purpose: to begin the Toy Problem
clc; clear;

%% Variables
problem_filename = fullfile("RectPhant","test_wgn2");
% N_scat = 1;
k_downsample_desired = 3;
seed = 43;
save_bool = true;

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
% % N_scat = 50;
% scat_std = 1;
% scat_mean = 0;
% roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);
epsilon = .0;
positions = [mean(roi_dims,2)' ; mean(roi_dims,2)'] + epsilon*[-1,0,0;1,0,0];
roi = roi_UserDefined(positions,[1 1]',roi_dims);

%% Image Generation model
% % define angles
N_angles_temp = 3; 
theta_min_temp=-4*pi/180;
theta_max_temp=-theta_min_temp;
angles = linspace(theta_min_temp,theta_max_temp,N_angles_temp);

% define zs
% k_downsample_desired = 2; % check if this was the final k_downsample
k_downsample_precalculated = max(1,ceil(fs_F2/2/f0));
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

% Set noise parameters in the imaging technique
imgTq.noise_enabled = true;
imgTq.noise_mode = 'snr';
imgTq.noise_snr_db = -30;
imgTq.noise_seed = 43; % Will be updated in the loop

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
imgen_mdl.imgTq.noise_enabled = true;
submodels = {mechanics_mdl,imgen_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.V = dataset(:,:,sample_no); 
data_in.verbose = verbose;
experiment_mdl = experiment_mdl.solve(data_in);
imgen_mdl = experiment_mdl.submodels{2};
RF_noisy = imgen_mdl.data_out.RF;

% pack models and solve
imgen_mdl.imgTq.noise_enabled = false;
submodels = {mechanics_mdl,imgen_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.V = dataset(:,:,sample_no); 
data_in.verbose = verbose;
experiment_mdl = experiment_mdl.solve(data_in);
imgen_mdl = experiment_mdl.submodels{2};
RF_clean = imgen_mdl.data_out.RF;

%% Setup figure saving
figure_folder = fullfile(data_folder, problem_filename);
[status,msg,msgID] = mkdir(figure_folder);

[Nz,Nx,Nt] = size(RF_clean);

% Get imaging axes for proper scaling
xs = imgen_mdl.data_out.xs;
zs = imgen_mdl.data_out.zs;
ts = imgen_mdl.data_out.ts;

%% Visualize RF z-x (Clean)
figure(3);
clf;
imagesc(xs*1000, zs*1000, RF_clean(:,:,1));
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title('RF z-x Image Clean (First Timestep)');
axis ij;
if save_bool
    saveas(gcf, fullfile(figure_folder, 'rf_zx_clean.png'));
end

%% Visualize RF z-T (Clean)
figure(4);
clf;
imagesc(ts*1000, zs*1000, squeeze(RF_clean(:,ceil(Nx/2),:)));
colorbar;
xlabel('Time (ms)');
ylabel('Depth z (mm)');
title(sprintf('RF z-T Image Clean (Center Line x=%.1fmm)', xs(ceil(Nx/2))*1000));
axis ij;
if save_bool
    saveas(gcf, fullfile(figure_folder, 'rf_zt_clean.png'));
end

%% Visualize RF FFT(zx) (Clean)
figure(5);
clf;
imagesc(abs(fftshift(fft2(RF_clean(:,:,1)))));
colorbar;
xlabel('Spatial Frequency k_x');
ylabel('Spatial Frequency k_z');
title('RF k-space (z-x) Clean');
if save_bool
    saveas(gcf, fullfile(figure_folder, 'rf_kspace_zx_clean.png'));
end

%% Visualize RF FFT(zT) (Clean)
figure(6);
clf;
imagesc(abs(fftshift(fft2(squeeze(RF_clean(:,ceil(Nx/2),:))))));
colorbar;
xlabel('Temporal Frequency');
ylabel('Spatial Frequency k_z');
title('RF k-space (z-T) Clean');
if save_bool
    saveas(gcf, fullfile(figure_folder, 'rf_kspace_zt_clean.png'));
end

%% Visualize RF z-x (Noisy)
figure(13);
clf;
imagesc(xs*1000, zs*1000, RF_noisy(:,:,1));
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title(sprintf('RF z-x Image Noisy (First Timestep, SNR=%.1f dB)', imgTq.noise_snr_db));
axis ij;
if save_bool
    saveas(gcf, fullfile(figure_folder, sprintf('rf_zx_noisy_SNR%02ddB.png', imgTq.noise_snr_db)));
end

%% Visualize RF z-T (Noisy)
figure(14);
clf;
imagesc(ts*1000, zs*1000, squeeze(RF_noisy(:,ceil(Nx/2),:)));
colorbar;
xlabel('Time (ms)');
ylabel('Depth z (mm)');
title(sprintf('RF z-T Image Noisy (Center Line x=%.1fmm, SNR=%.1f dB)', xs(ceil(Nx/2))*1000, imgTq.noise_snr_db));
axis ij;
if save_bool
    saveas(gcf, fullfile(figure_folder, sprintf('rf_zt_noisy_SNR%02ddB.png', imgTq.noise_snr_db)));
end

%% Visualize RF FFT(zx) (Noisy)
figure(15);
clf;
imagesc(abs(fftshift(fft2(RF_noisy(:,:,1)))));
colorbar;
xlabel('Spatial Frequency k_x');
ylabel('Spatial Frequency k_z');
title(sprintf('RF k-space (z-x) Noisy (SNR=%.1f dB)', imgTq.noise_snr_db));
if save_bool
    saveas(gcf, fullfile(figure_folder, sprintf('rf_kspace_zx_noisy_SNR%02ddB.png', imgTq.noise_snr_db)));
end

%% Visualize RF FFT(zT) (Noisy)
figure(16);
clf;
imagesc(abs(fftshift(fft2(squeeze(RF_noisy(:,ceil(Nx/2),:))))));
colorbar;
xlabel('Temporal Frequency');
ylabel('Spatial Frequency k_z');
title(sprintf('RF k-space (z-T) Noisy (SNR=%.1f dB)', imgTq.noise_snr_db));
if save_bool
    saveas(gcf, fullfile(figure_folder, sprintf('rf_kspace_zt_noisy_SNR%02ddB.png', imgTq.noise_snr_db)));
end

%% Clean vs Noisy Image Line Comparison
figure(17);
clf;

% Extract center image line from first timestep
center_line_idx = ceil(Nx/2);
clean_line = RF_clean(:, center_line_idx, 1);
noisy_line = RF_noisy(:, center_line_idx, 1);

% Calculate MSE
mse_value = mean((clean_line - noisy_line).^2);

% Calculate ratio of difference to clean signal in dB
difference = noisy_line - clean_line;
% Use RMS to avoid issues with near-zero values
clean_rms = sqrt(mean(clean_line.^2));
difference_rms = sqrt(mean(difference.^2));
difference_ratio_db = 20 * log10(clean_rms/difference_rms);

% Plot comparison
plot(zs*1000, clean_line, 'b-', 'LineWidth', 2, 'DisplayName', 'Clean');
hold on;
plot(zs*1000, noisy_line, 'r--', 'LineWidth', 1.5, 'DisplayName', sprintf('Noisy (SNR=%.1f dB)', imgTq.noise_snr_db));
xlabel('Depth z (mm)');
ylabel('RF Amplitude');
title(sprintf('RF Image Line Comparison (x=%.1fmm); SNR=%.1f dB\nMSE=%.2e, Clean/Difference=%.1f dB', ...
    xs(center_line_idx)*1000, imgTq.noise_snr_db, mse_value, difference_ratio_db));
legend('show', 'Location', 'best');
grid on;
hold off;

if save_bool
    saveas(gcf, fullfile(figure_folder, sprintf('rf_line_comparison_SNR%02ddB.png', imgTq.noise_snr_db)));
end

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end
