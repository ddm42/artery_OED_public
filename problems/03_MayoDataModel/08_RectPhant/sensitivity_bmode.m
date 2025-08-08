% Daniel Michael - ddm42
%
% Purpose: Sensitivity analysis for B-mode image-based scatterer distributions
% Compares dispersion curves and velocity spacetime observations across 
% 5 different B-mode images, each mapping to a single scatterer distribution
% using the SCATGAN method from roi_BmodeScatterers
clc; clear;

%% Variables
problem_filename = "RectPhant";
N_scat = 500;
N_images_override = 100;
k_downsample_desired = 3;
seed = 43; % Fixed seed for reproducible scatterer generation from each B-mode

% scatterer map parameters
sigma_min = 0.1;
sigma_max = 0.4;

%% Add Path
% Thinkpad
addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

% Macbook Air
% addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
% addpath("/Users/ddm42/gitRepos/FieldII/m_files/")
% data_folder = '/Users/ddm42/Library/CloudStorage/GoogleDrive-defensedaniel@gmail.com/My Drive/1_Work-Duke-Research/Artery_Research/data/artery_OED/';

% make directory
figure_folder = fullfile(data_folder,problem_filename,"sensitivity_bmode");
[status,msg,msgID] = mkdir(figure_folder);
if ~status
    fprintf("%s\n",msg)
    fprintf(msgID)
end

%% Import Mayo Data
data_folder_Mayo = fullfile(data_folder,"ML_Data_2025","a");
data_folder_Mayo = string(data_folder_Mayo{1}(1:end-1));
data_filename_Mayo = "Dataset_5pos_both_small_controls.mat";
MC_struct = load(fullfile(data_folder_Mayo,data_filename_Mayo));

% Postprocess Mayo Dataset
[metadata_T,dataset] = MayoData_postprocessing(MC_struct.dataset,MC_struct.profiles,MC_struct.elasVal,MC_struct.viscVal);
clear MC_struct

%% Define B-mode Images Array
data_struct = load(fullfile(data_folder,"MayoDataOED","IQDataset.mat"));
bmode_images = abs(data_struct.IQ);
[Nz_bmode,Nx_bmode,N_images] = size(bmode_images);
N_images = N_images_override;
xs_bmode = data_struct.x';
zs_bmode = data_struct.z'; % Example: 25mm to 27.5mm depth

fprintf('Using %d B-mode images of size [%d x %d]\n', N_images, Nz_bmode, Nx_bmode);
fprintf('B-mode spatial extent: x=[%.1f, %.1f]mm, z=[%.1f, %.1f]mm\n', ...
    xs_bmode(1)*1000, xs_bmode(end)*1000, zs_bmode(1)*1000, zs_bmode(end)*1000);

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

%% Define Region of Interest dimensions
% roi_dims = [emit_aperture.xc_min,emit_aperture.xc_max;receive_aperture.yc_min,receive_aperture.yc_max;.025,.02575];
roi_dims = [-.019,.019;receive_aperture.yc_min,receive_aperture.yc_max;.025,.02575];

%% Image Generation model parameters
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
QuadrantFilter = 0;
z_min_fft = .0251;
z_max_fft = .0256;
x_res_factor = 100;
t_res_factor = 20;
x_mask_lims = [-Inf,-.006,.006,Inf];
x_mask_vals = [1,0,1];

fft_mdl = model_NUFFT(z_min_fft,z_max_fft,QuadrantFilter,x_res_factor, ...
                t_res_factor,x_mask_lims,x_mask_vals);

%% Dispersion Model
dispersion_mdl = model_DispersionCurve();
f_range = [100,500]; % Hz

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

%% Storage for results
dispersion_curves = cell(N_images, 1);
spacetime_data = cell(N_images, 1);
kspace_data = cell(N_images, 1);
f_ls_all = cell(N_images, 1);
k_ls_all = cell(N_images, 1);
scatterer_distributions = cell(N_images, 1); % Store scatterer info for analysis

%% Loop through different B-mode images
fprintf('Running sensitivity analysis for %d B-mode images...\n', N_images);
fprintf('Each B-mode image maps to a single scatterer distribution using SCATGAN method\n');
fprintf('Number of scatterers per distribution: %d\n', N_scat);

% Choose Mayo sample
sample_no = 66;
data_in.V = dataset(:,:,sample_no); 
data_in.verbose = 0; % Reduce verbosity for batch processing

for img_idx = 1:N_images
    fprintf('Processing B-mode image %d/%d...\n', img_idx, N_images);
    
    % Create ROI with B-mode scatterer distribution
    bmode_img = bmode_images(:,:,img_idx);
    roi = roi_BmodeScatterers(N_scat, roi_dims, bmode_img, xs_bmode, zs_bmode, ...
                              sigma_min, sigma_max, seed);
    
    % Create image generation model with this ROI
    imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,ts,1);
    
    % Combine submodels
    submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
    experiment_mdl = model_SuperModel(submodels);
    
    % Solve Supermodel
    experiment_mdl = experiment_mdl.solve(data_in);
    
    % Unpack models
    submodels = experiment_mdl.submodels;
    fft_mdl = submodels{5};
    dispersion_mdl = submodels{6};
    
    % Store results
    dispersion_curves{img_idx} = dispersion_mdl.data_out.c_dispersion;
    spacetime_data{img_idx} = fft_mdl.data_out.vm_spacetime;
    kspace_data{img_idx} = fft_mdl.data_out.vm_kspace;
    f_ls_all{img_idx} = fft_mdl.data_out.f_ls;
    k_ls_all{img_idx} = fft_mdl.data_out.k_ls;
    
    % Store scatterer distribution info
    [positions, amplitudes] = roi.create();
    scatterer_distributions{img_idx}.positions = positions;
    scatterer_distributions{img_idx}.amplitudes = amplitudes;
    scatterer_distributions{img_idx}.bmode_image = bmode_img;
end

% atcr_range_upper_bound = experiment_mdl.data_out.atcr_range_upper_bound;

%% Visualization
fprintf('Creating comparison plots...\n');

%% Plot 1: B-mode Images and Scatterer Distributions (First 4 Only)
figure(1);
N_images_plot = min(4, N_images);

% Calculate global colorbar range across first 4 b-mode images
bmode_global_min = inf;
bmode_global_max = -inf;
for img_idx = 1:N_images_plot
    bmode_img = bmode_images(:,:,img_idx);
    bmode_global_min = min(bmode_global_min, min(bmode_img(:)));
    bmode_global_max = max(bmode_global_max, max(bmode_img(:)));
end

for img_idx = 1:N_images_plot
    subplot(1, N_images_plot, img_idx);
    imagesc(xs_bmode*1000, zs_bmode*1000, bmode_images(:,:,img_idx));
    colorbar;
    xlabel('Lateral (mm)');
    ylabel('Axial (mm)');
    title(sprintf('B-mode Image %d', img_idx));
    axis ij;
    
    % Set consistent colorbar range for all subplots
    clim([bmode_global_min, bmode_global_max]);
end
sgtitle('B-mode Images and Corresponding Scatterer Distributions (First 4)');
saveas(gcf,fullfile(figure_folder,'bmode_images.png'))

%% Plot 2: Dispersion Curve Comparison (Up to 10 curves)
figure(2);
N_curves_plot = min(10, N_images);
colors = lines(N_curves_plot);
for img_idx = 1:N_curves_plot
    plot(f_ls_all{img_idx}, dispersion_curves{img_idx}, ...
         'Color', colors(img_idx,:), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('B-mode %d', img_idx));
    hold on
end
xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
title('Dispersion Curves: B-mode Image Sensitivity (Up to 10)');
legend('show', 'Location', 'best');
grid on;
xlim(f_range);
ylim([1 10]);
hold off;
saveas(gcf,fullfile(figure_folder,'dispersion_curves_comparison.png'))

%% Plot 3: Spacetime Velocity Observations Comparison (First 4 as horizontal row)
figure(3);
N_spacetime_plot = min(4, N_images);

% Calculate global colorbar range across first 4 images
global_min = inf;
global_max = -inf;
for img_idx = 1:N_spacetime_plot
    vm_data = spacetime_data{img_idx};
    global_min = min(global_min, min(vm_data(:)));
    global_max = max(global_max, max(vm_data(:)));
end

for img_idx = 1:N_spacetime_plot
    subplot(1, N_spacetime_plot, img_idx);
    
    % Get data for this image
    vm_data = spacetime_data{img_idx};
    xs_plot = fft_mdl.data_out.xs;
    ts_plot = fft_mdl.data_out.ts;
    
    % Create spacetime plot
    imagesc(ts_plot*1000, xs_plot*1000, vm_data);
    colorbar;
    ylabel('Position (mm)');
    xlabel('Time (ms)');
    title(sprintf('Spacetime Velocities - B-mode %d', img_idx));
    axis ij;
    
    % Set consistent colorbar range for all subplots
    clim([global_min, global_max]);
end
saveas(gcf,fullfile(figure_folder,'spacetime_velocity_comparison.png'))


%% Plot 5: Dispersion Curve Statistics
figure(5);

% Calculate statistics 
f_ls_common = f_ls_all{1}; % Assume all have same frequency vector
c_matrix = zeros(length(f_ls_common), N_images);

for img_idx = 1:N_images
    c_matrix(:, img_idx) = dispersion_curves{img_idx};
end

c_mean = mean(c_matrix, 2);
c_std = std(c_matrix, 0, 2);

% Plot mean with error bars
errorbar(f_ls_common, c_mean, c_std, 'k-', 'LineWidth', 2);
hold on;

xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
title('Dispersion Curve Statistics: Mean ± Std across B-mode Images');
legend('Mean ± Std', 'Location', 'best');
grid on;
xlim(f_range);
ylim([0 10]);
hold off;
saveas(gcf,fullfile(figure_folder,'dispersion_curve_statistics.png'))

%% Plot 6: K-space Velocity Observations Comparison (First 4 as horizontal row)
figure(6);
N_kspace_plot = min(4, N_images);

% Calculate global colorbar range across first 4 k-space images
kspace_global_min = inf;
kspace_global_max = -inf;
for img_idx = 1:N_kspace_plot
    vm_kspace = kspace_data{img_idx};
    kspace_global_min = min(kspace_global_min, min(vm_kspace(:)));
    kspace_global_max = max(kspace_global_max, max(vm_kspace(:)));
end

for img_idx = 1:N_kspace_plot
    subplot(1, N_kspace_plot, img_idx);
    
    % Get k-space data for this image
    vm_kspace = kspace_data{img_idx};
    k_ls_plot = k_ls_all{img_idx};
    f_ls_plot = f_ls_all{img_idx};
    
    % Create k-space plot
    imagesc(f_ls_plot, k_ls_plot, vm_kspace);
    colorbar;
    ylabel('Wavenumber k (rad/m)');
    xlabel('Frequency f (Hz)');
    title(sprintf('K-space Velocities - B-mode %d', img_idx));
    axis xy;
    xlim(f_range)
    ylim([0 500])
    
    % Set consistent colorbar range for all subplots
    clim([kspace_global_min, kspace_global_max]);
end
saveas(gcf,fullfile(figure_folder,'kspace_velocity_comparison.png'))

%% Plot 7: K-space Coefficient of Variation Map
figure(7);

% Calculate coefficient of variation across all k-space images
% First, ensure all k-space data have the same dimensions
k_ls_common = k_ls_all{1};
f_ls_common = f_ls_all{1};
kspace_stack = zeros(length(k_ls_common), length(f_ls_common), N_images);

for img_idx = 1:N_images
    kspace_stack(:, :, img_idx) = kspace_data{img_idx};
end

% Calculate mean and standard deviation across the third dimension
kspace_mean = mean(kspace_stack, 3);
kspace_std = std(kspace_stack, 0, 3);

% Calculate coefficient of variation (CV = std/mean)
% Avoid division by zero by setting small mean values to NaN
kspace_cv = kspace_std ./ kspace_mean;
kspace_cv(abs(kspace_mean) < 1e-10) = NaN;

% Create the coefficient of variation plot
imagesc(f_ls_common, k_ls_common, kspace_cv);
colorbar;
ylabel('Wavenumber k (rad/m)');
xlabel('Frequency f (Hz)');
title('Coefficient of Variation of K-space Velocities Across B-mode Images');
axis xy;
xlim(f_range);
ylim([0 500]);
saveas(gcf,fullfile(figure_folder,'kspace_cv_map.png'))

%% Plot 8: Scatterer Amplitude Statistics
figure(8);
all_amplitudes = [];
amplitude_labels = [];
for img_idx = 1:N_images
    amps = scatterer_distributions{img_idx}.amplitudes;
    all_amplitudes = [all_amplitudes; amps];
    amplitude_labels = [amplitude_labels; img_idx * ones(length(amps), 1)];
end

boxplot(all_amplitudes, amplitude_labels, 'Labels', cellstr(num2str((1:N_images)')));
xlabel('B-mode Image Index');
ylabel('Scatterer Amplitude');
title('Scatterer Amplitude Distributions by B-mode Image');
grid on;
saveas(gcf,fullfile(figure_folder,'scatterer_amplitude_distributions.png'))

%% Calculate and display quantitative sensitivity metrics
fprintf('\n=== B-mode Image Sensitivity Analysis Results ===\n');
fprintf('Number of B-mode images tested: %d\n', N_images);
fprintf('SCATGAN parameters: σ_min=%.2f, σ_max=%.2f\n', sigma_min, sigma_max);
fprintf('Number of scatterers per distribution: %d\n', N_scat);
fprintf('Fixed seed for reproducible generation: %d\n', seed);

% Amplitude statistics
all_mean_amps = cellfun(@(x) mean(x.amplitudes), scatterer_distributions);
all_std_amps = cellfun(@(x) std(x.amplitudes), scatterer_distributions);

fprintf('\nScatterer Amplitude Statistics:\n');
fprintf('  Mean amplitudes: [%.3f, %.3f, %.3f, %.3f, %.3f]\n', all_mean_amps);
fprintf('  Std amplitudes:  [%.3f, %.3f, %.3f, %.3f, %.3f]\n', all_std_amps);
fprintf('  Overall range: %.3f - %.3f\n', min(all_mean_amps), max(all_mean_amps));

%% End program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end

fprintf('\nB-mode sensitivity analysis complete. Results saved to workspace variables:\n');
fprintf('  dispersion_curves - cell array of dispersion curves\n');
fprintf('  spacetime_data - cell array of spacetime velocity data\n');
fprintf('  kspace_data - cell array of k-space velocity data\n');
fprintf('  f_ls_all - cell array of frequency vectors\n');
fprintf('  k_ls_all - cell array of wavenumber vectors\n');
fprintf('  scatterer_distributions - cell array of scatterer info\n');
fprintf('  bmode_images - array of input B-mode images\n');