% Daniel Michael - ddm42
%
% Purpose: Create multi-SNR comparison plots similar to SingleSample_ManySNRs.m
% Recreates figure(15) style plots using saved sensitivity analysis data
% Three separate figures: 1) Velocity/K-space/Dispersion, 2) IQ analysis, 3) RF analysis

clc; clear;

%% Configuration
problem_filename = "RectPhant";
snr_values_db = [0,-2.5,-5];  % SNR values to load (in descending order for display)
f_range = [100,600]; % Hz - frequency range for plots
save_bool = true; % Set to false to skip saving figures

%% Folder Paths
data_folder = getDataFolder();
base_figure_folder = fullfile(data_folder, problem_filename, "sensitivity_wgn");
output_folder = fullfile(base_figure_folder, "multi_snr_comparison");
[status,msg,msgID] = mkdir(output_folder);

%% Load data for each SNR level
N_snr = length(snr_values_db);
all_snr_data = cell(N_snr, 1);

fprintf('Loading sensitivity analysis results for multi-SNR comparison...\n');
fprintf('SNR values: [%s] dB\n', num2str(snr_values_db));

for snr_idx = 1:N_snr
    current_snr_db = snr_values_db(snr_idx);
    fprintf('Loading SNR %.1f dB data...\n', current_snr_db);
    
    % Define paths
    snr_folder = fullfile(base_figure_folder, sprintf('SNR_%02ddB', current_snr_db));
    mat_file = fullfile(snr_folder, sprintf('sensitivity_results_SNR%02ddB.mat', current_snr_db));
    
    % Check if file exists
    if ~isfile(mat_file)
        error('Required file not found: %s', mat_file);
    end
    
    % Load data
    load(mat_file, 'snr_results');
    
    % Store relevant data for plotting
    all_snr_data{snr_idx} = struct();
    all_snr_data{snr_idx}.snr_db = current_snr_db;
    all_snr_data{snr_idx}.mu1 = snr_results.mu1;
    all_snr_data{snr_idx}.mu2 = snr_results.mu2;
    
    % Clean reference data
    all_snr_data{snr_idx}.clean = snr_results.clean_data;
    
    % First noise sample data
    all_snr_data{snr_idx}.first_sample = struct();
    all_snr_data{snr_idx}.first_sample.spacetime_data = snr_results.spacetime_data{1};
    all_snr_data{snr_idx}.first_sample.kspace_data = snr_results.kspace_data{1};
    all_snr_data{snr_idx}.first_sample.dispersion_curve = snr_results.dispersion_curves{1};
    all_snr_data{snr_idx}.first_sample.rf_first_timestep = snr_results.rf_first_timestep{1};
    all_snr_data{snr_idx}.first_sample.rf_slice_x10mm = snr_results.rf_slice_x10mm{1};
    all_snr_data{snr_idx}.first_sample.iq_first_timestep = snr_results.iq_first_timestep{1};
    all_snr_data{snr_idx}.first_sample.iq_slice_x10mm = snr_results.iq_slice_x10mm{1};
    all_snr_data{snr_idx}.first_sample.vm_first_timestep = snr_results.vm_first_timestep{1};

    % All dispersion curves and noise seeds for figures 1 & 3 style plots
    all_snr_data{snr_idx}.all_dispersion_curves = snr_results.dispersion_curves;
    all_snr_data{snr_idx}.noise_seeds = snr_results.noise_seeds;
    
    % Frequency and wavenumber vectors
    all_snr_data{snr_idx}.f_ls = snr_results.f_ls_all{1};
    all_snr_data{snr_idx}.k_ls = snr_results.k_ls_all{1};
    
    % Axes information
    experiment_mdl = snr_results.experiment_mdl;
    imgen_mdl = experiment_mdl.getSubmodel('model_ImageGeneration');
    iqdemod_mdl = experiment_mdl.getSubmodel('model_IQdemod');
    atcr_mdl = experiment_mdl.getSubmodel('model_Autocorrelation');
    fft_mdl = experiment_mdl.getSubmodel('model_FFT');
    dispersion_mdl = experiment_mdl.getSubmodel('model_DispersionCurve');

    all_snr_data{snr_idx}.axes = struct();
    all_snr_data{snr_idx}.axes.xs_spacetime = fft_mdl.data_out.xs;
    all_snr_data{snr_idx}.axes.ts_spacetime = fft_mdl.data_out.ts;
    all_snr_data{snr_idx}.axes.rf_xs = imgen_mdl.data_out.xs;
    all_snr_data{snr_idx}.axes.rf_zs = imgen_mdl.data_out.zs;
    all_snr_data{snr_idx}.axes.rf_ts = imgen_mdl.data_out.ts;
    all_snr_data{snr_idx}.axes.iq_xs = imgen_mdl.data_out.xs;
    all_snr_data{snr_idx}.axes.iq_zs = iqdemod_mdl.data_out.zs;
    all_snr_data{snr_idx}.axes.iq_ts = imgen_mdl.data_out.ts;
    all_snr_data{snr_idx}.axes.vm_xs = imgen_mdl.data_out.xs;
    all_snr_data{snr_idx}.axes.vm_zs = atcr_mdl.data_out.zs;

end

fprintf('Data loading complete.\n');

%% Get material properties for title
mu1 = all_snr_data{1}.mu1;
mu2 = all_snr_data{1}.mu2;

%% Figure 1: Velocity/K-space/Dispersion Comparison (similar to SingleSample_ManySNRs figure 15)
figure(25);
clf;

% Calculate global color limits for consistent scaling
% Particle velocity limits
v_min = inf; v_max = -inf;
for snr_idx = 1:N_snr
    v_data = all_snr_data{snr_idx}.first_sample.spacetime_data;
    v_min = min(v_min, min(v_data(:)));
    v_max = max(v_max, max(v_data(:)));
end
v_clean = all_snr_data{1}.clean.spacetime_data;
v_min = min(v_min, min(v_clean(:)));
v_max = max(v_max, max(v_clean(:)));

% K-space limits  
k_min = inf; k_max = -inf;
for snr_idx = 1:N_snr
    k_data = all_snr_data{snr_idx}.first_sample.kspace_data;
    k_min = min(k_min, min(k_data(:)));
    k_max = max(k_max, max(k_data(:)));
end
k_clean = all_snr_data{1}.clean.kspace_data;
k_min = min(k_min, min(k_clean(:)));
k_max = max(k_max, max(k_clean(:)));

for snr_idx = 1:N_snr
    current_snr_db = all_snr_data{snr_idx}.snr_db;
    
    % Row 1: Particle Velocity (spacetime)
    subplot(3, N_snr+1, snr_idx);
    imagesc(all_snr_data{snr_idx}.axes.ts_spacetime*1000, all_snr_data{snr_idx}.axes.xs_spacetime*1000, ...
            all_snr_data{snr_idx}.first_sample.spacetime_data, [v_min v_max]);
    xlabel('Time (ms)');
    if snr_idx == 1
        ylabel({'{\bf\fontsize{14}Particle Velocity}', '{\rm\fontsize{11}Position x (mm)}'}, 'Interpreter','tex');
    else
        ylabel('Position x (mm)');
    end
    colorbar;
    title(sprintf('SNR=%.1f dB', current_snr_db));
    axis ij;
    
    % Row 2: K-space Velocity Spectrum
    subplot(3, N_snr+1, snr_idx + (N_snr+1));
    imagesc(all_snr_data{snr_idx}.f_ls, all_snr_data{snr_idx}.k_ls, ...
            all_snr_data{snr_idx}.first_sample.kspace_data, [k_min k_max]);
    xlabel('Frequency (Hz)');
    if snr_idx == 1
        ylabel({'{\bf\fontsize{14}Spectrum Magnitude}', '{\rm\fontsize{11}Wavenumber k (rad/m)}'}, 'Interpreter','tex');
    else
        ylabel('Wavenumber k (rad/m)');
    end
    colorbar;
    axis xy;
    xlim(f_range);
    ylim([0 500]);
    
    % Row 3: Dispersion Curves
    subplot(3, N_snr+1, snr_idx + 2*(N_snr+1));
    plot(all_snr_data{snr_idx}.f_ls, all_snr_data{snr_idx}.first_sample.dispersion_curve, ...
         'b-', 'LineWidth', 1.5);
    hold on;
    plot(all_snr_data{snr_idx}.clean.f_ls, all_snr_data{snr_idx}.clean.dispersion_curve, ...
         'r--', 'LineWidth', 1.5);
    hold off;
    xlabel('Frequency (Hz)');
    if snr_idx == 1
        ylabel({'{\bf\fontsize{14}Dispersion Curve}', '{\rm\fontsize{11}Phase Velocity (m/s)}'}, 'Interpreter','tex');
    else
        ylabel('Phase Velocity (m/s)');
    end
    xlim(f_range);
    ylim([0 12]);
    grid on;
    if snr_idx == 1
        legend('Noisy', 'Clean', 'Location', 'southeast');
    end
end

% Pure Signal Column (rightmost)
m = N_snr + 1;

% Row 1: Clean Particle Velocity
subplot(3, N_snr+1, m);
imagesc(all_snr_data{1}.axes.ts_spacetime*1000, all_snr_data{1}.axes.xs_spacetime*1000, ...
        all_snr_data{1}.clean.spacetime_data, [v_min v_max]);
xlabel('Time (ms)');
ylabel('Position x (mm)');
colorbar;
title('Pure Signal');
axis ij;

% Row 2: Clean K-space
subplot(3, N_snr+1, m + (N_snr+1));
imagesc(all_snr_data{1}.clean.f_ls, all_snr_data{1}.clean.k_ls, ...
        all_snr_data{1}.clean.kspace_data, [k_min k_max]);
xlabel('Frequency (Hz)');
ylabel('Wavenumber k (rad/m)');
colorbar;
axis xy;
xlim(f_range);
ylim([0 500]);

% Row 3: Clean Dispersion Curve
subplot(3, N_snr+1, m + 2*(N_snr+1));
plot(all_snr_data{1}.clean.f_ls, all_snr_data{1}.clean.dispersion_curve, ...
     'r-', 'LineWidth', 1.5);
xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
xlim(f_range);
ylim([0 12]);
grid on;
legend('Pure Signal', 'Location', 'southeast');

sgtitle(sprintf('White Gaussian Noise Sensitivity: μ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));

if save_bool
    print(gcf, fullfile(output_folder, 'velocity_kspace_dispersion_comparison.png'), '-dpng', '-r300');
end

%% Figure 2: IQ Analysis (z-x and z-T)
figure(26);
clf;

% Calculate global color limits for IQ data
iq_zx_min = inf; iq_zx_max = -inf;
iq_zt_min = inf; iq_zt_max = -inf;

for snr_idx = 1:N_snr
    iq_zx_data = abs(all_snr_data{snr_idx}.first_sample.iq_first_timestep);
    iq_zt_data = abs(all_snr_data{snr_idx}.first_sample.iq_slice_x10mm);
    iq_zx_min = min(iq_zx_min, min(iq_zx_data(:)));
    iq_zx_max = max(iq_zx_max, max(iq_zx_data(:)));
    iq_zt_min = min(iq_zt_min, min(iq_zt_data(:)));
    iq_zt_max = max(iq_zt_max, max(iq_zt_data(:)));
end

iq_zx_clean = abs(all_snr_data{1}.clean.iq_first_timestep);
iq_zt_clean = abs(all_snr_data{1}.clean.iq_slice_x10mm);
iq_zx_min = min(iq_zx_min, min(iq_zx_clean(:)));
iq_zx_max = max(iq_zx_max, max(iq_zx_clean(:)));
iq_zt_min = min(iq_zt_min, min(iq_zt_clean(:)));
iq_zt_max = max(iq_zt_max, max(iq_zt_clean(:)));

for snr_idx = 1:N_snr
    current_snr_db = all_snr_data{snr_idx}.snr_db;
    
    % Row 1: IQ z-x (first timestep)
    subplot(2, N_snr+1, snr_idx);
    imagesc(all_snr_data{snr_idx}.axes.iq_xs*1000, all_snr_data{snr_idx}.axes.iq_zs*1000, ...
            abs(all_snr_data{snr_idx}.first_sample.iq_first_timestep), [iq_zx_min iq_zx_max]);
    xlabel('Position x (mm)');
    if snr_idx == 1
        ylabel({'{\bf\fontsize{14}IQ z-x}', '{\rm\fontsize{11}Depth z (mm)}'}, 'Interpreter','tex');
    else
        ylabel('Depth z (mm)');
    end
    colorbar;
    title(sprintf('SNR=%.1f dB', current_snr_db));
    axis ij;
    
    % Row 2: IQ z-T (slice at x=-10mm)
    subplot(2, N_snr+1, snr_idx + (N_snr+1));
    imagesc(all_snr_data{snr_idx}.axes.iq_ts*1000, all_snr_data{snr_idx}.axes.iq_zs*1000, ...
            abs(all_snr_data{snr_idx}.first_sample.iq_slice_x10mm), [iq_zt_min iq_zt_max]);
    xlabel('Time (ms)');
    if snr_idx == 1
        ylabel({'{\bf\fontsize{14}IQ z-T (x=-10mm)}', '{\rm\fontsize{11}Depth z (mm)}'}, 'Interpreter','tex');
    else
        ylabel('Depth z (mm)');
    end
    colorbar;
    axis ij;
end

% Pure Signal Column
m = N_snr + 1;

% Row 1: Clean IQ z-x
subplot(2, N_snr+1, m);
imagesc(all_snr_data{1}.axes.iq_xs*1000, all_snr_data{1}.axes.iq_zs*1000, ...
        abs(all_snr_data{1}.clean.iq_first_timestep), [iq_zx_min iq_zx_max]);
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
colorbar;
title('Pure Signal');
axis ij;

% Row 2: Clean IQ z-T
subplot(2, N_snr+1, m + (N_snr+1));
imagesc(all_snr_data{1}.axes.iq_ts*1000, all_snr_data{1}.axes.iq_zs*1000, ...
        abs(all_snr_data{1}.clean.iq_slice_x10mm), [iq_zt_min iq_zt_max]);
xlabel('Time (ms)');
ylabel('Depth z (mm)');
colorbar;
axis ij;

sgtitle(sprintf('IQ Signal Analysis: White Gaussian Noise Sensitivity: μ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));

if save_bool
    print(gcf, fullfile(output_folder, 'iq_analysis_comparison.png'), '-dpng', '-r300');
end

%% Figure 3: RF Analysis (z-x and z-T)
figure(27);
clf;

% Calculate global color limits for RF data
rf_zx_min = inf; rf_zx_max = -inf;
rf_zt_min = inf; rf_zt_max = -inf;

for snr_idx = 1:N_snr
    rf_zx_data = abs(all_snr_data{snr_idx}.first_sample.rf_first_timestep);
    rf_zt_data = abs(all_snr_data{snr_idx}.first_sample.rf_slice_x10mm);
    rf_zx_min = min(rf_zx_min, min(rf_zx_data(:)));
    rf_zx_max = max(rf_zx_max, max(rf_zx_data(:)));
    rf_zt_min = min(rf_zt_min, min(rf_zt_data(:)));
    rf_zt_max = max(rf_zt_max, max(rf_zt_data(:)));
end

rf_zx_clean = abs(all_snr_data{1}.clean.rf_first_timestep);
rf_zt_clean = abs(all_snr_data{1}.clean.rf_slice_x10mm);
rf_zx_min = min(rf_zx_min, min(rf_zx_clean(:)));
rf_zx_max = max(rf_zx_max, max(rf_zx_clean(:)));
rf_zt_min = min(rf_zt_min, min(rf_zt_clean(:)));
rf_zt_max = max(rf_zt_max, max(rf_zt_clean(:)));

for snr_idx = 1:N_snr
    current_snr_db = all_snr_data{snr_idx}.snr_db;
    
    % Row 1: RF z-x (first timestep)
    subplot(2, N_snr+1, snr_idx);
    imagesc(all_snr_data{snr_idx}.axes.rf_xs*1000, all_snr_data{snr_idx}.axes.rf_zs*1000, ...
            abs(all_snr_data{snr_idx}.first_sample.rf_first_timestep), [rf_zx_min rf_zx_max]);
    xlabel('Position x (mm)');
    if snr_idx == 1
        ylabel({'{\bf\fontsize{14}RF z-x}', '{\rm\fontsize{11}Depth z (mm)}'}, 'Interpreter','tex');
    else
        ylabel('Depth z (mm)');
    end
    colorbar;
    title(sprintf('SNR=%.1f dB', current_snr_db));
    axis ij;
    
    % Row 2: RF z-T (slice at x=-10mm)
    subplot(2, N_snr+1, snr_idx + (N_snr+1));
    imagesc(all_snr_data{snr_idx}.axes.rf_ts*1000, all_snr_data{snr_idx}.axes.rf_zs*1000, ...
            abs(all_snr_data{snr_idx}.first_sample.rf_slice_x10mm), [rf_zt_min rf_zt_max]);
    xlabel('Time (ms)');
    if snr_idx == 1
        ylabel({'{\bf\fontsize{14}RF z-T (x=-10mm)}', '{\rm\fontsize{11}Depth z (mm)}'}, 'Interpreter','tex');
    else
        ylabel('Depth z (mm)');
    end
    colorbar;
    axis ij;
end

% Pure Signal Column
m = N_snr + 1;

% Row 1: Clean RF z-x
subplot(2, N_snr+1, m);
imagesc(all_snr_data{1}.axes.rf_xs*1000, all_snr_data{1}.axes.rf_zs*1000, ...
        abs(all_snr_data{1}.clean.rf_first_timestep), [rf_zx_min rf_zx_max]);
xlabel('Position x (mm)');
ylabel('Depth z (mm)');
colorbar;
title('Pure Signal');
axis ij;

% Row 2: Clean RF z-T
subplot(2, N_snr+1, m + (N_snr+1));
imagesc(all_snr_data{1}.axes.rf_ts*1000, all_snr_data{1}.axes.rf_zs*1000, ...
        abs(all_snr_data{1}.clean.rf_slice_x10mm), [rf_zt_min rf_zt_max]);
xlabel('Time (ms)');
ylabel('Depth z (mm)');
colorbar;
axis ij;

sgtitle(sprintf('RF Signal Analysis: White Gaussian Noise Sensitivity: μ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));

if save_bool
    print(gcf, fullfile(output_folder, 'rf_analysis_comparison.png'), '-dpng', '-r300');
end

%% Figure 4: Combined Dispersion Analysis (Figures 1 & 3 from sensitivity results)
figure(28);
clf;

% Parameters for dispersion curve plotting
N_curves_plot = min(6, length(all_snr_data{1}.noise_seeds));
colors = lines(N_curves_plot);

for snr_idx = 1:N_snr
    current_snr_db = all_snr_data{snr_idx}.snr_db;
    dispersion_curves = all_snr_data{snr_idx}.all_dispersion_curves;
    f_ls = all_snr_data{snr_idx}.f_ls;
    noise_seeds = all_snr_data{snr_idx}.noise_seeds;

    % Row 1: Individual dispersion curves (like Figure 1 from sensitivity results)
    subplot(2, N_snr+1, snr_idx);

    for seed_idx = 1:N_curves_plot
        plot(f_ls, dispersion_curves{seed_idx}, ...
             'Color', colors(seed_idx,:), 'LineWidth', 1.5);
        hold on;
    end
    hold off;

    xlabel('Frequency (Hz)');
    if snr_idx == 1
        ylabel({'{\bf\fontsize{14}Dispersion Samples}', '{\rm\fontsize{11}Phase Velocity (m/s)}'}, 'Interpreter','tex');
    else
        ylabel('Phase Velocity (m/s)');
    end
    title(sprintf('SNR=%.1f dB', current_snr_db));
    xlim(f_range);
    ylim([0 12]);
    grid on;

    % Row 2: Statistics (mean ± std, like Figure 3 from sensitivity results)
    subplot(2, N_snr+1, snr_idx + (N_snr+1));

    % Calculate statistics across all seeds for current SNR
    N_seeds = length(noise_seeds);
    c_matrix = zeros(length(f_ls), N_seeds);

    for seed_idx = 1:N_seeds
        c_matrix(:, seed_idx) = dispersion_curves{seed_idx};
    end

    c_mean = mean(c_matrix, 2);
    c_std = std(c_matrix, 0, 2);

    % Plot mean with error bars
    errorbar(f_ls, c_mean, c_std, 'k-', 'LineWidth', 1);

    xlabel('Frequency (Hz)');
    if snr_idx == 1
        ylabel({'{\bf\fontsize{14}Statistics}', '{\rm\fontsize{11}Phase Velocity (m/s)}'}, 'Interpreter','tex');
    else
        ylabel('Phase Velocity (m/s)');
    end
    xlim(f_range);
    ylim([0 12]);
    grid on;
end

% Clean Signal Column (rightmost)
m = N_snr + 1;

% Row 1: Clean dispersion curve (multiple times to match sample view)
subplot(2, N_snr+1, m);
for i = 1:N_curves_plot
    plot(all_snr_data{1}.clean.f_ls, all_snr_data{1}.clean.dispersion_curve, ...
         'Color', colors(i,:), 'LineWidth', 1.5);
    hold on;
end
hold off;
xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
title('Pure Signal');
xlim(f_range);
ylim([0 12]);
grid on;

% Row 2: Clean dispersion curve (single line for statistics)
subplot(2, N_snr+1, m + (N_snr+1));
plot(all_snr_data{1}.clean.f_ls, all_snr_data{1}.clean.dispersion_curve, ...
     'r-', 'LineWidth', 2);
xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
xlim(f_range);
ylim([0 12]);
grid on;

sgtitle(sprintf('Dispersion Analysis: White Gaussian Noise Sensitivity: μ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));

if save_bool
    print(gcf, fullfile(output_folder, 'dispersion_analysis_comparison.png'), '-dpng', '-r300');
end

%% Summary
fprintf('\n=== Multi-SNR Comparison Plot Generation Complete ===\n');
fprintf('Four comparison figures created:\n');
fprintf('  1. Figure 25: Velocity/K-space/Dispersion comparison\n');
fprintf('  2. Figure 26: IQ signal analysis (z-x and z-T)\n');
fprintf('  3. Figure 27: RF signal analysis (z-x and z-T)\n');
fprintf('  4. Figure 28: Dispersion analysis (samples + statistics)\n');
if save_bool
    fprintf('All figures saved to: %s\n', output_folder);
end