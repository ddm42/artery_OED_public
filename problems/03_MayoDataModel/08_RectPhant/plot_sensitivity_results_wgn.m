% Daniel Michael - ddm42
%
% Purpose: Load and plot sensitivity analysis results from saved .mat files
% This script allows you to reproduce plots from sensitivity_wgn.m results
% without re-running the full analysis

clc; clear;

%% Configuration
problem_filename = "RectPhant";
snr_value_db = -10;  % SNR value to load
f_range = [100,600]; % Hz - frequency range for plots
save_bool = true; % Set to false to skip saving figures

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

%% Base folders
base_figure_folder = fullfile(data_folder, problem_filename, "sensitivity_wgn");

%% Load and plot results for each SNR level
fprintf('Loading and plotting sensitivity analysis results...\n');
fprintf('SNR value: [%s] dB\n', num2str(snr_value_db));

% Define paths - use same folder structure as sensitivity_wgn.m
output_folder = fullfile(base_figure_folder, sprintf('SNR_%02ddB', snr_value_db));
mat_file = fullfile(output_folder, sprintf('sensitivity_results_SNR%02ddB.mat', snr_value_db));

% Load data
fprintf('Loading data from: %s\n', mat_file);
load(mat_file, 'snr_results');

% Extract data
dispersion_curves = snr_results.dispersion_curves;
spacetime_data = snr_results.spacetime_data;
kspace_data = snr_results.kspace_data;
rf_first_timestep = snr_results.rf_first_timestep;
rf_slice_x10mm = snr_results.rf_slice_x10mm;
iq_first_timestep = snr_results.iq_first_timestep;
iq_slice_x10mm = snr_results.iq_slice_x10mm;
vm_first_timestep = snr_results.vm_first_timestep;
noise_seeds = snr_results.noise_seeds;
N_seeds = length(noise_seeds);

% Extract clean reference data
clean_data = snr_results.clean_data;

% Extract axes for different data types
experiment_mdl = snr_results.experiment_mdl;
imgen_mdl = experiment_mdl.getSubmodel('model_ImageGeneration');
iqdemod_mdl = experiment_mdl.getSubmodel('model_IQdemod');
atcr_mdl = experiment_mdl.getSubmodel('model_Autocorrelation');
fft_mdl = experiment_mdl.getSubmodel('model_FFT');
dispersion_mdl = experiment_mdl.getSubmodel('model_DispersionCurve');

rf_xs = imgen_mdl.data_out.xs;
rf_zs = imgen_mdl.data_out.zs;
rf_ts = imgen_mdl.data_out.ts;
iq_xs = rf_xs;
iq_zs = iqdemod_mdl.data_out.zs;
iq_ts = rf_ts;
vm_xs = rf_xs;
vm_zs = atcr_mdl.data_out.zs;
vm_ts = atcr_mdl.data_out.ts;
xs_spacetime = fft_mdl.data_out.xs;
ts_spacetime = fft_mdl.data_out.ts;
f_ls_all = snr_results.f_ls_all;
k_ls_all = snr_results.k_ls_all;

fprintf('Loaded data for %d noise realizations\n', N_seeds);

%% Extract material parameters for titles
mu1 = snr_results.mu1;
mu2 = snr_results.mu2;

%% Plot 1: Dispersion Curve Comparison (Up to 10 curves)
figure(1);
clf; % Clear figure
N_curves_plot = min(6, N_seeds);
colors = lines(N_curves_plot);
for seed_idx = 1:N_curves_plot
    plot(f_ls_all{seed_idx}, dispersion_curves{seed_idx}, ...
         'Color', colors(seed_idx,:), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('Noise Seed %d', noise_seeds(seed_idx)));
    hold on
end
xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
title(sprintf('Dispersion Curve Samples (Up to 6, SNR=%.1f dB)\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', snr_value_db, mu1, mu2));
legend('show', 'Location', 'best');
grid on;
xlim(f_range);
ylim([0 10]);
hold off;
if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('dispersion_curves_comparison_SNR%02ddB.png', snr_value_db)));
end

%% Plot 2: Spacetime Velocity Observations Comparison (First 4 as horizontal row)
figure(2);
clf; % Clear figure
N_spacetime_plot = min(4, N_seeds);

% Calculate global colorbar range across first 4 seeds
global_min = inf;
global_max = -inf;
for seed_idx = 1:N_spacetime_plot
    vm_data = spacetime_data{seed_idx};
    global_min = min(global_min, min(vm_data(:)));
    global_max = max(global_max, max(vm_data(:)));
end

for seed_idx = 1:N_spacetime_plot
    subplot(1, N_spacetime_plot, seed_idx);
    
    % Get data for this seed
    vm_data = spacetime_data{seed_idx};
    
    % Create spacetime plot using saved axes
    imagesc(ts_spacetime*1000, xs_spacetime*1000, vm_data);
    colorbar;
    ylabel('Position (mm)');
    xlabel('Time (ms)');
    title(sprintf('Seed %d', noise_seeds(seed_idx)));
    axis ij;
    
    % Set consistent colorbar range for all subplots
    clim([global_min, global_max]);
end

sgtitle(sprintf('Spacetime Velocities (SNR=%.1f dB): μ₁=%.0f kPa, μ₂=%.1f Pa·s',snr_value_db, mu1, mu2))

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('spacetime_velocity_comparison_SNR%02ddB.png', snr_value_db)));
end

%% Plot 3: Dispersion Curve Statistics
figure(3);
clf; % Clear figure

% Calculate statistics across all seeds for current SNR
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

% % Plot individual curves in light gray
% for seed_idx = 1:N_seeds
%     plot(f_ls_common, c_matrix(:, seed_idx), '--', 'Color', [0.7 0.7 0.7], ...
%          'LineWidth', 0.5, 'HandleVisibility', 'off');
% end

xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
title(sprintf('Dispersion Curve Statistics (SNR=%.1f dB)\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', snr_value_db, mu1, mu2));
legend('Mean ± Std', 'Location', 'best');
grid on;
xlim(f_range);
ylim([0 10]);
hold off;
if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('dispersion_curve_statistics_SNR%02ddB.png', snr_value_db)));
end

%% Plot 4: K-space Velocity Observations Comparison (First 4 as horizontal row)
figure(4);
clf; % Clear figure
N_kspace_plot = min(4, N_seeds);

% Calculate global colorbar range across first 4 k-space images
kspace_global_min = inf;
kspace_global_max = -inf;
for seed_idx = 1:N_kspace_plot
    vm_kspace = kspace_data{seed_idx};
    kspace_global_min = min(kspace_global_min, min(vm_kspace(:)));
    kspace_global_max = max(kspace_global_max, max(vm_kspace(:)));
end

for seed_idx = 1:N_kspace_plot
    subplot(1, N_kspace_plot, seed_idx);
    
    % Get k-space data for this seed
    vm_kspace = kspace_data{seed_idx};
    k_ls_plot = k_ls_all{seed_idx};
    f_ls_plot = f_ls_all{seed_idx};
    
    % Create k-space plot
    imagesc(f_ls_plot, k_ls_plot, vm_kspace);
    colorbar;
    ylabel('Wavenumber k (rad/m)');
    xlabel('Frequency f (Hz)');
    title(sprintf('Seed %d', noise_seeds(seed_idx)));
    axis xy;
    xlim(f_range);
    ylim([0 500]);
    
    % Set consistent colorbar range for all subplots
    clim([kspace_global_min, kspace_global_max]);
end

sgtitle(sprintf('K-space Velocities (SNR=%.1f dB): μ₁=%.0f kPa, μ₂=%.1f Pa·s', snr_value_db, mu1, mu2))

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('kspace_velocity_comparison_SNR%02ddB.png', snr_value_db)));
end

%% Plot 5: RF z-x Comparison (First 4 as horizontal row)
figure(5);
clf; % Clear figure
N_rf_zx_plot = min(4, N_seeds);

% Calculate global colorbar range across first 4 RF z-x images
rf_zx_global_min = inf;
rf_zx_global_max = -inf;
for seed_idx = 1:N_rf_zx_plot
    rf_data = abs(rf_first_timestep{seed_idx}); % Use magnitude for RF
    rf_zx_global_min = min(rf_zx_global_min, min(rf_data(:)));
    rf_zx_global_max = max(rf_zx_global_max, max(rf_data(:)));
end

for seed_idx = 1:N_rf_zx_plot
    subplot(1, N_rf_zx_plot, seed_idx);

    % Get RF z-x data for this seed
    rf_data = abs(rf_first_timestep{seed_idx});

    % Create RF z-x plot
    imagesc(rf_xs*1000, rf_zs*1000, rf_data);
    colorbar;
    ylabel('Depth z (mm)');
    xlabel('Position x (mm)');
    title(sprintf('Seed %d', noise_seeds(seed_idx)));
    axis ij;

    % Set consistent colorbar range for all subplots
    clim([rf_zx_global_min, rf_zx_global_max]);
end

sgtitle(sprintf('RF z-x Images (First Timestep, SNR=%.1f dB): μ₁=%.0f kPa, μ₂=%.1f Pa·s', snr_value_db, mu1, mu2))

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('rf_zx_comparison_SNR%02ddB.png', snr_value_db)));
end

%% Plot 6: RF z-t Comparison (First 4 as horizontal row)
figure(6);
clf; % Clear figure
N_rf_zt_plot = min(4, N_seeds);

% Calculate global colorbar range across first 4 RF z-t images
rf_zt_global_min = inf;
rf_zt_global_max = -inf;
for seed_idx = 1:N_rf_zt_plot
    rf_data = abs(rf_slice_x10mm{seed_idx}); % Use magnitude for RF
    rf_zt_global_min = min(rf_zt_global_min, min(rf_data(:)));
    rf_zt_global_max = max(rf_zt_global_max, max(rf_data(:)));
end

for seed_idx = 1:N_rf_zt_plot
    subplot(1, N_rf_zt_plot, seed_idx);

    % Get RF z-t data for this seed
    rf_data = abs(rf_slice_x10mm{seed_idx});

    % Create RF z-t plot
    imagesc(rf_ts*1000, rf_zs*1000, rf_data);
    colorbar;
    ylabel('Depth z (mm)');
    xlabel('Time (ms)');
    title(sprintf('Seed %d', noise_seeds(seed_idx)));
    axis ij;

    % Set consistent colorbar range for all subplots
    clim([rf_zt_global_min, rf_zt_global_max]);
end

sgtitle(sprintf('RF z-t Images (x=-10mm, SNR=%.1f dB): μ₁=%.0f kPa, μ₂=%.1f Pa·s', snr_value_db, mu1, mu2))

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('rf_zt_comparison_SNR%02ddB.png', snr_value_db)));
end

%% Plot 7: IQ z-x Comparison (First 4 as horizontal row)
figure(7);
clf; % Clear figure
N_iq_zx_plot = min(4, N_seeds);

% Calculate global colorbar range across first 4 IQ z-x images
iq_zx_global_min = inf;
iq_zx_global_max = -inf;
for seed_idx = 1:N_iq_zx_plot
    iq_data = abs(iq_first_timestep{seed_idx}); % Use magnitude for IQ
    iq_zx_global_min = min(iq_zx_global_min, min(iq_data(:)));
    iq_zx_global_max = max(iq_zx_global_max, max(iq_data(:)));
end

for seed_idx = 1:N_iq_zx_plot
    subplot(1, N_iq_zx_plot, seed_idx);

    % Get IQ z-x data for this seed
    iq_data = abs(iq_first_timestep{seed_idx});

    % Create IQ z-x plot
    imagesc(iq_xs*1000, iq_zs*1000, iq_data);
    colorbar;
    ylabel('Depth z (mm)');
    xlabel('Position x (mm)');
    title(sprintf('Seed %d', noise_seeds(seed_idx)));
    axis ij;

    % Set consistent colorbar range for all subplots
    clim([iq_zx_global_min, iq_zx_global_max]);
end

sgtitle(sprintf('IQ z-x Images (First Timestep, SNR=%.1f dB): μ₁=%.0f kPa, μ₂=%.1f Pa·s', snr_value_db, mu1, mu2))

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('iq_zx_comparison_SNR%02ddB.png', snr_value_db)));
end

%% Plot 8: IQ z-t Comparison (First 4 as horizontal row)
figure(8);
clf; % Clear figure
N_iq_zt_plot = min(4, N_seeds);

% Calculate global colorbar range across first 4 IQ z-t images
iq_zt_global_min = inf;
iq_zt_global_max = -inf;
for seed_idx = 1:N_iq_zt_plot
    iq_data = abs(iq_slice_x10mm{seed_idx}); % Use magnitude for IQ
    iq_zt_global_min = min(iq_zt_global_min, min(iq_data(:)));
    iq_zt_global_max = max(iq_zt_global_max, max(iq_data(:)));
end

for seed_idx = 1:N_iq_zt_plot
    subplot(1, N_iq_zt_plot, seed_idx);

    % Get IQ z-t data for this seed
    iq_data = abs(iq_slice_x10mm{seed_idx});

    % Create IQ z-t plot
    imagesc(iq_ts*1000, iq_zs*1000, iq_data);
    colorbar;
    ylabel('Depth z (mm)');
    xlabel('Time (ms)');
    title(sprintf('Seed %d', noise_seeds(seed_idx)));
    axis ij;

    % Set consistent colorbar range for all subplots
    clim([iq_zt_global_min, iq_zt_global_max]);
end

sgtitle(sprintf('IQ z-t Images (x=-10mm, SNR=%.1f dB): μ₁=%.0f kPa, μ₂=%.1f Pa·s', snr_value_db, mu1, mu2))

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('iq_zt_comparison_SNR%02ddB.png', snr_value_db)));
end

%% Plot 9: K-space Coefficient of Variation Map
figure(9);
clf; % Clear figure

% Calculate coefficient of variation across all k-space images for current SNR
% First, ensure all k-space data have the same dimensions
k_ls_common = k_ls_all{1};
f_ls_common = f_ls_all{1};
kspace_stack = zeros(length(k_ls_common), length(f_ls_common), N_seeds);

for seed_idx = 1:N_seeds
    kspace_stack(:, :, seed_idx) = kspace_data{seed_idx};
end

% Calculate mean and standard deviation across the third dimension
kspace_mean = mean(kspace_stack, 3);
kspace_std = std(kspace_stack, 0, 3);

% Calculate coefficient of variation (CV = std/mean)
% Avoid division by zero by setting small mean values to NaN
kspace_cv = kspace_std ./ kspace_mean;
% kspace_cv(abs(kspace_mean) < 1e-10) = NaN;

% Create the coefficient of variation plot
imagesc(f_ls_common, k_ls_common, kspace_cv);
colorbar;
ylabel('Wavenumber k (rad/m)');
xlabel('Frequency f (Hz)');
title(sprintf('Coefficient of Variation of K-space Velocities\n(SNR=%.1f dB): μ₁=%.0f kPa, μ₂=%.1f Pa·s', snr_value_db, mu1, mu2));
axis xy;
xlim(f_range);
ylim([0 500]);
if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('kspace_cv_map_SNR%02ddB.png', snr_value_db)));
end

%% Display quantitative metrics for current SNR
fprintf('\n=== Quantitative Metrics (SNR=%.1f dB) ===\n', snr_value_db);
fprintf('Number of noise realizations: %d\n', N_seeds);
fprintf('Noise seeds: [%s]\n', num2str(noise_seeds));

% Calculate some basic statistics
all_curves = cell2mat(dispersion_curves')';
mean_cv = mean(kspace_cv(:));
std_cv = std(kspace_cv(:));

fprintf('Mean coefficient of variation across k-space: %.4f ± %.4f\n', mean_cv, std_cv);

% Frequency-specific statistics
freq_indices = f_ls_common >= f_range(1) & f_ls_common <= f_range(2);
freq_subset = f_ls_common(freq_indices);
curves_subset = all_curves(freq_indices, :);

freq_means = mean(curves_subset, 2);
freq_stds = std(curves_subset, 0, 2);
freq_cvs = freq_stds ./ freq_means;

fprintf('Dispersion curve statistics in %.0f-%.0f Hz range:\n', f_range(1), f_range(2));
fprintf('  Mean phase velocity: %.3f ± %.3f m/s\n', mean(freq_means), std(freq_means));
fprintf('  Mean CV: %.4f ± %.4f\n', mean(freq_cvs), std(freq_cvs));

fprintf('Plots saved for SNR %.1f dB\n', snr_value_db);

%% Additional Plots: Clean vs Noisy vs Coefficient of Variation Analysis
fprintf('Creating additional noise analysis plots...\n');

% Choose a representative noisy sample for comparison
noisy_idx = 1; % Use first noise sample

%% Plot 10: V_kspace Analysis (Clean, Noisy, COV)
figure(10);
clf;

% Calculate coefficient of variation for k-space
kspace_stack = zeros([size(kspace_data{1}), N_seeds]);
for seed_idx = 1:N_seeds
    kspace_stack(:,:,seed_idx) = kspace_data{seed_idx};
end
kspace_mean = mean(kspace_stack, 3);
kspace_std = std(kspace_stack, 0, 3);
kspace_cv = kspace_std ./ kspace_mean;
% kspace_cv(abs(kspace_mean) < 1e-10) = NaN;

subplot(1,3,1);
imagesc(clean_data.f_ls, clean_data.k_ls, clean_data.kspace_data);
colorbar;
xlabel('Frequency (Hz)');
ylabel('Wavenumber k (rad/m)');
title('V_{kspace} Clean (No Noise)');
axis xy;
xlim(f_range);
ylim([0 500]);

subplot(1,3,2);
imagesc(f_ls_all{noisy_idx}, k_ls_all{noisy_idx}, kspace_data{noisy_idx});
colorbar;
xlabel('Frequency (Hz)');
ylabel('Wavenumber k (rad/m)');
title(sprintf('V_{kspace} Noisy (Seed %d, SNR=%.1f dB)', noise_seeds(noisy_idx), snr_value_db));
axis xy;
xlim(f_range);
ylim([0 500]);

subplot(1,3,3);
imagesc(f_ls_all{1}, k_ls_all{1}, kspace_cv);
colorbar;
xlabel('Frequency (Hz)');
ylabel('Wavenumber k (rad/m)');
title('V_{kspace} Coefficient of Variation');
axis xy;
xlim(f_range);
ylim([0 500]);

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('vkspace_analysis_SNR%02ddB.png', snr_value_db)));
end

%% Plot 11: RF z-x Analysis (First timestep)
figure(11);
clf;

% Calculate coefficient of variation for RF first timestep
rf_zx_stack = zeros([size(rf_first_timestep{1}), N_seeds]);
for seed_idx = 1:N_seeds
    rf_zx_stack(:,:,seed_idx) = abs(rf_first_timestep{seed_idx}); % Use magnitude for RF
end
rf_zx_mean = mean(rf_zx_stack, 3);
rf_zx_std = std(rf_zx_stack, 0, 3);
rf_zx_cv = rf_zx_std ./ rf_zx_mean;
% rf_zx_cv(abs(rf_zx_mean) < 1e-10) = NaN;

subplot(1,3,1);
imagesc(rf_xs*1000, rf_zs*1000, abs(clean_data.rf_first_timestep));
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title('RF z-x Clean (No Noise)');
axis ij;

subplot(1,3,2);
imagesc(rf_xs*1000, rf_zs*1000, abs(rf_first_timestep{noisy_idx}));
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title(sprintf('RF z-x Noisy (Seed %d, SNR=%.1f dB)', noise_seeds(noisy_idx), snr_value_db));
axis ij;

subplot(1,3,3);
imagesc(rf_xs*1000, rf_zs*1000, rf_zx_cv);
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title('RF z-x Coefficient of Variation');
axis ij;

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('rf_zx_analysis_SNR%02ddB.png', snr_value_db)));
end

%% Plot 12: RF z-T Analysis (Slice at x=-10mm)
figure(12);
clf;

% Calculate coefficient of variation for RF z-T slice
rf_zt_stack = zeros([size(rf_slice_x10mm{1}), N_seeds]);
for seed_idx = 1:N_seeds
    rf_zt_stack(:,:,seed_idx) = abs(rf_slice_x10mm{seed_idx}); % Use magnitude for RF
end
rf_zt_mean = mean(rf_zt_stack, 3);
rf_zt_std = std(rf_zt_stack, 0, 3);
rf_zt_cv = rf_zt_std ./ rf_zt_mean;
% rf_zt_cv(abs(rf_zt_mean) < 1e-10) = NaN;

subplot(1,3,1);
imagesc(rf_ts*1000, rf_zs*1000, abs(clean_data.rf_slice_x10mm));
colorbar;
xlabel('Time (ms)');
ylabel('Depth z (mm)');
title('RF z-T Clean (No Noise)');
axis ij;

subplot(1,3,2);
imagesc(rf_ts*1000, rf_zs*1000, abs(rf_slice_x10mm{noisy_idx}));
colorbar;
xlabel('Time (ms)');
ylabel('Depth z (mm)');
title(sprintf('RF z-T Noisy (Seed %d, SNR=%.1f dB)', noise_seeds(noisy_idx), snr_value_db));
axis ij;

subplot(1,3,3);
imagesc(rf_ts*1000, rf_zs*1000, rf_zt_cv);
colorbar;
xlabel('Time (ms)');
ylabel('Depth z (mm)');
title('RF z-T Coefficient of Variation');
axis ij;

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('rf_zt_analysis_SNR%02ddB.png', snr_value_db)));
end

%% Plot 13: IQ z-x Analysis (First timestep)
figure(13);
clf;

% Calculate coefficient of variation for IQ first timestep
iq_zx_stack = zeros([size(iq_first_timestep{1}), N_seeds]);
for seed_idx = 1:N_seeds
    iq_zx_stack(:,:,seed_idx) = abs(iq_first_timestep{seed_idx}); % Use magnitude for IQ
end
iq_zx_mean = mean(iq_zx_stack, 3);
iq_zx_std = std(iq_zx_stack, 0, 3);
iq_zx_cv = iq_zx_std ./ iq_zx_mean;
% iq_zx_cv(abs(iq_zx_mean) < 1e-10) = NaN;

subplot(1,3,1);
imagesc(iq_xs*1000, iq_zs*1000, abs(clean_data.iq_first_timestep));
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title('IQ z-x Clean (No Noise)');
axis ij;

subplot(1,3,2);
imagesc(iq_xs*1000, iq_zs*1000, abs(iq_first_timestep{noisy_idx}));
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title(sprintf('IQ z-x Noisy (Seed %d, SNR=%.1f dB)', noise_seeds(noisy_idx), snr_value_db));
axis ij;

subplot(1,3,3);
imagesc(iq_xs*1000, iq_zs*1000, iq_zx_cv);
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title('IQ z-x Coefficient of Variation');
axis ij;

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('iq_zx_analysis_SNR%02ddB.png', snr_value_db)));
end

%% Plot 14: IQ z-T Analysis (Slice at x=-10mm)
figure(14);
clf;

% Calculate coefficient of variation for IQ z-T slice
iq_zt_stack = zeros([size(iq_slice_x10mm{1}), N_seeds]);
for seed_idx = 1:N_seeds
    iq_zt_stack(:,:,seed_idx) = abs(iq_slice_x10mm{seed_idx}); % Use magnitude for IQ
end
iq_zt_mean = mean(iq_zt_stack, 3);
iq_zt_std = std(iq_zt_stack, 0, 3);
iq_zt_cv = iq_zt_std ./ iq_zt_mean;
% iq_zt_cv(abs(iq_zt_mean) < 1e-10) = NaN;

subplot(1,3,1);
imagesc(iq_ts*1000, iq_zs*1000, abs(clean_data.iq_slice_x10mm));
colorbar;
xlabel('Time (ms)');
ylabel('Depth z (mm)');
title('IQ z-T Clean (No Noise)');
axis ij;

subplot(1,3,2);
imagesc(iq_ts*1000, iq_zs*1000, abs(iq_slice_x10mm{noisy_idx}));
colorbar;
xlabel('Time (ms)');
ylabel('Depth z (mm)');
title(sprintf('IQ z-T Noisy (Seed %d, SNR=%.1f dB)', noise_seeds(noisy_idx), snr_value_db));
axis ij;

subplot(1,3,3);
imagesc(iq_ts*1000, iq_zs*1000, iq_zt_cv);
colorbar;
xlabel('Time (ms)');
ylabel('Depth z (mm)');
title('IQ z-T Coefficient of Variation');
axis ij;

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('iq_zt_analysis_SNR%02ddB.png', snr_value_db)));
end

%% Plot 15: Particle Velocity z-x Analysis (First timestep)
figure(15);
clf;

% Calculate coefficient of variation for velocity first timestep
vm_zx_stack = zeros([size(vm_first_timestep{1}), N_seeds]);
for seed_idx = 1:N_seeds
    vm_zx_stack(:,:,seed_idx) = vm_first_timestep{seed_idx};
end
vm_zx_mean = mean(vm_zx_stack, 3);
vm_zx_std = std(vm_zx_stack, 0, 3);
vm_zx_cv = vm_zx_std ./ vm_zx_mean;
% vm_zx_cv(abs(vm_zx_mean) < 1e-10) = NaN;

subplot(1,3,1);
imagesc(vm_xs*1000, vm_zs*1000, clean_data.vm_first_timestep);
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title('Velocity z-x Clean (No Noise)');
axis ij;

subplot(1,3,2);
imagesc(vm_xs*1000, vm_zs*1000, vm_first_timestep{noisy_idx});
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title(sprintf('Velocity z-x Noisy (Seed %d, SNR=%.1f dB)', noise_seeds(noisy_idx), snr_value_db));
axis ij;

subplot(1,3,3);
imagesc(vm_xs*1000, vm_zs*1000, vm_zx_cv);
colorbar;
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
title('Velocity z-x Coefficient of Variation');
axis ij;

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('velocity_zx_analysis_SNR%02ddB.png', snr_value_db)));
end

%% Plot 16: V_spacetime Analysis (Clean, Noisy, COV)
figure(16);
clf;

% Calculate coefficient of variation for spacetime data
spacetime_stack = zeros([size(spacetime_data{1}), N_seeds]);
for seed_idx = 1:N_seeds
    spacetime_stack(:,:,seed_idx) = spacetime_data{seed_idx};
end
spacetime_mean = mean(spacetime_stack, 3);
spacetime_std = std(spacetime_stack, 0, 3);
spacetime_cv = spacetime_std ./ spacetime_mean;
% spacetime_cv(abs(spacetime_mean) < 1e-10) = NaN;

subplot(1,3,1);
imagesc(ts_spacetime*1000, xs_spacetime*1000, clean_data.spacetime_data);
colorbar;
xlabel('Time (ms)');
ylabel('Position x (mm)');
title('Clean (No Noise)');
axis ij;

subplot(1,3,2);
imagesc(ts_spacetime*1000, xs_spacetime*1000, spacetime_data{noisy_idx});
colorbar;
xlabel('Time (ms)');
ylabel('Position x (mm)');
title(sprintf('Noisy (Seed %d, SNR=%.1f dB)', noise_seeds(noisy_idx), snr_value_db));
axis ij;

subplot(1,3,3);
imagesc(ts_spacetime*1000, xs_spacetime*1000, spacetime_cv);
colorbar;
xlabel('Time (ms)');
ylabel('Position x (mm)');
title('Coefficient of Variation');
axis ij;

sgtitle(sprintf('V_{spacetime}: μ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2))

if save_bool
    saveas(gcf, fullfile(output_folder, sprintf('spacetime_analysis_SNR%02ddB.png', snr_value_db)));
end

fprintf('Additional noise analysis plots completed for SNR %.1f dB\n', snr_value_db);

%% Summary
fprintf('\n=== Plot Generation Complete ===\n');
if save_bool
    fprintf('All regenerated plots saved to: %s\n', output_folder);
end