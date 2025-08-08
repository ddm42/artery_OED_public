% Daniel Michael - ddm42
%
% Purpose: Sensitivity analysis for scatterer distribution effects
% Compares dispersion curves and velocity spacetime observations across 
% 5 different scatterer distribution samples using the same parameters
% as MayoData_one_image_fullwave.m
clc; clear;

%% Variables
problem_filename = "RectPhant";
N_scat = 200;
k_downsample_desired = 3;
seed = 43;
seeds = 1:5;
N_seeds = length(seeds);

%% Add Path
% Thinkpad
% addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
% addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
% data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

% % Macbook Air
addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
addpath("/Users/ddm42/gitRepos/FieldII/m_files/")
data_folder = '/Users/ddm42/Library/CloudStorage/GoogleDrive-defensedaniel@gmail.com/My Drive/1_Work-Duke-Research/Artery_Research/data/artery_OED/';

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

%% FFT Model
QuadrantFilter = 0;
z_min_fft = .0251;
z_max_fft = .0256;
x_res_factor = 100; % factor used to increase spectrum resolution
t_res_factor = 20; % factor used to increase spectrum resolution
x_mask_lims = [-Inf,-.006,.006,Inf];
x_mask_vals = [1,0,1];

fft_mdl = model_NUFFT(z_min_fft,z_max_fft,QuadrantFilter,x_res_factor, ...
                t_res_factor,x_mask_lims,x_mask_vals);

%% Dispersion Model
dispersion_mdl = model_DispersionCurve();
f_range = [100,500]; % Hz

%% Combine supermodels
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);

%% Dataset Prep
% scale dataset (particle velocities)
fdemod = f0;
% atcr_range_upper_bound = c*f_t/fdemod/8; % computed for reference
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
dispersion_curves = cell(N_seeds, 1);
spacetime_data = cell(N_seeds, 1);
f_ls_all = cell(N_seeds, 1);

%% Loop through different scatterer distributions
fprintf('Running sensitivity analysis for %d scatterer distributions...\n', N_seeds);

% choose Mayo sample
sample_no = 66;
data_in.V = dataset(:,:,sample_no); 
data_in.verbose = 0; % Reduce verbosity for batch processing

for seed_idx = 1:N_seeds
    fprintf('Processing scatterer distribution %d/%d (seed=%d)...\n', seed_idx, N_seeds, seeds(seed_idx));
    
    % Define Region of Interest with current seed
    [~,imgen_idx] = experiment_mdl.getSubmodel('model_ImageGeneration');
    experiment_mdl.submodels{imgen_idx}.roi.seed = seeds(seed_idx);
    
    % solve Supermodel
    experiment_mdl = experiment_mdl.solve(data_in);
    
    % Unpack models
    submodels = experiment_mdl.submodels;
    fft_mdl = submodels{5};
    dispersion_mdl = submodels{6};
    
    % Store results
    dispersion_curves{seed_idx} = dispersion_mdl.data_out.c_dispersion;
    spacetime_data{seed_idx} = fft_mdl.data_out.vm_spacetime;
    f_ls_all{seed_idx} = fft_mdl.data_out.f_ls;
end

atcr_range_upper_bound = experiment_mdl.data_out.atcr_range_upper_bound;

%% Visualization
fprintf('Creating comparison plots...\n');

%% Plot 1: Dispersion Curve Comparison
figure(1);
colors = lines(N_seeds);
for seed_idx = 1:N_seeds
    plot(f_ls_all{seed_idx}, dispersion_curves{seed_idx}, ...
         'Color', colors(seed_idx,:), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('Seed %d', seeds(seed_idx)));
    hold on
end
xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
title('Dispersion Curves: Scatterer Distribution Sensitivity');
legend('show', 'Location', 'best');
grid on;
xlim(f_range);
ylim([0 10]);
hold off;

%% Plot 2: Spacetime Velocity Observations Comparison
figure(2);
n_cols = ceil(sqrt(N_seeds));
n_rows = ceil(N_seeds / n_cols);

% Calculate global colorbar range across all seeds
global_min = inf;
global_max = -inf;
for seed_idx = 1:N_seeds
    vm_data = spacetime_data{seed_idx};
    global_min = min(global_min, min(vm_data(:)));
    global_max = max(global_max, max(vm_data(:)));
end

for seed_idx = 1:N_seeds
    subplot(n_rows, n_cols, seed_idx);
    
    % Get data for this seed
    vm_data = spacetime_data{seed_idx};
    xs_plot = fft_mdl.data_out.xs;
    ts_plot = fft_mdl.data_out.ts;
    
    % Create spacetime plot
    imagesc(ts_plot*1000, xs_plot*1000, vm_data);
    colorbar;
    ylabel('Position (mm)');
    xlabel('Time (ms)');
    title(sprintf('Spacetime Velocities - Seed %d', seeds(seed_idx)));
    axis ij;
    
    % Set consistent colorbar range for all subplots
    clim([global_min, global_max]);
end

%% Plot 3: Particle Velocity at x = 10 mm over Time
figure(3);
colors = lines(N_seeds);

% Find the index closest to x = 10 mm = 0.01 m
xs_plot = fft_mdl.data_out.xs;
[~, x_idx] = min(abs(xs_plot - 0.01));
actual_x = xs_plot(x_idx);

for seed_idx = 1:N_seeds
    vm_data = spacetime_data{seed_idx};
    ts_plot = fft_mdl.data_out.ts;
    
    % Extract velocity time series at the selected x position
    velocity_time_series = vm_data(x_idx, :);
    
    plot(ts_plot*1000, velocity_time_series, ...
         'Color', colors(seed_idx,:), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('Seed %d', seeds(seed_idx)));
    hold on;
end

xlabel('Time (ms)');
ylabel('Particle Velocity (m/s)');
title(sprintf('Particle Velocity vs Time at x = %.1f mm', actual_x*1000));
legend('show', 'Location', 'best');
grid on;
hold off;

%% Plot 4: Dispersion Curve Statistics
figure(4);

% Calculate statistics across all seeds
f_ls_common = f_ls_all{1}; % Assume all have same frequency vector
c_matrix = zeros(length(f_ls_common), N_seeds);

for seed_idx = 1:N_seeds
    c_matrix(:, seed_idx) = dispersion_curves{seed_idx};
end

c_mean = mean(c_matrix, 2);
c_std = std(c_matrix, 0, 2);

% Plot mean with error bars
errorbar(f_ls_common, c_mean, c_std, 'k-', 'LineWidth', 2);
hold on;

% Plot individual curves in light gray
for seed_idx = 1:N_seeds
    plot(f_ls_common, c_matrix(:, seed_idx), '--', 'Color', [0.7 0.7 0.7], ...
         'LineWidth', 0.5, 'HandleVisibility', 'off');
end

xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
title('Dispersion Curve Statistics (Mean ± Std)');
legend('Mean ± Std', 'Location', 'best');
grid on;
xlim(f_range);
ylim([0 10]);
hold off;

%% Calculate and display quantitative sensitivity metrics
fprintf('\n=== Scatterer Distribution Sensitivity Analysis Results ===\n');
fprintf('Number of scatterer distributions tested: %d\n', N_seeds);
fprintf('Scatterer seeds: [%s]\n', num2str(seeds));
fprintf('Number of scatterers per distribution: %d\n', N_scat);

% Dispersion curve sensitivity metrics
% freq_band = f_ls_common >= f_range(1) & f_ls_common <= f_range(2); % Focus on main frequency band
% c_band = c_matrix(freq_band, :);

% rel_std_mean = mean(c_std(freq_band) ./ c_mean(freq_band)) * 100;
% max_range = max(max(c_band) - min(c_band));

% fprintf('\nDispersion Curve Sensitivity (%.0f-%.0f Hz band):\n',f_range(1),f_range(2));
% fprintf('  Mean relative standard deviation: %.2f%%\n', rel_std_mean);
% fprintf('  Maximum velocity range across seeds: %.3f m/s\n', max_range);
% fprintf('  Mean velocity: %.3f ± %.3f m/s\n', mean(c_mean(freq_band)), mean(c_std(freq_band)));

%% End program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end

fprintf('\nSensitivity analysis complete. Results saved to workspace variables:\n');
fprintf('  dispersion_curves - cell array of dispersion curves\n');
fprintf('  spacetime_data - cell array of spacetime velocity data\n');
fprintf('  f_ls_all - cell array of frequency vectors\n');