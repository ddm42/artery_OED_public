% Daniel Michael - ddm42
%
% Purpose: Investigate what causes jumpiness in dispersion curves
% Based on RectPhant_one_image.m
% Tests: 1) Varying x_mask_lims inner boundaries
%        2) Increasing x sampling rate in image generation
% Metric: L2 norm of the slope of the dispersion curve

clc; clear;

%% Variables
problem_filename = "RectPhant";
N_scat = 500;
k_downsample_desired = 3;
seed = 43;

%% Add Path
% Thinkpad
% addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
% addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
% data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

% % Macbook Air
addpath(genpath("/Users/ddm42/gitRepos/artery_OED/"))
addpath("/Users/ddm42/gitRepos/FieldII/m_files/")
data_folder = '/Users/ddm42/Library/CloudStorage/GoogleDrive-defensedaniel@gmail.com/My Drive/1_Work-Duke-Research/Artery_Research/data/artery_OED/';

% % iomechlab cluster
% addpath(genpath("/home/ddm42/artery_OED/"))
% addpath("/home/ddm42/FieldII/")
% data_folder = '/data/ddm42/artery_OED/';

% % Gross 20 Windows
% addpath(genpath("C:\Users\ddm42\gitRepos\artery_OED\"))
% addpath("C:\Users\ddm42\gitRepos\FieldII\")
% data_folder = "E:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

% Create output folder
output_folder = fullfile(data_folder, problem_filename, "dispersion_jumpiness_analysis");
[status,msg,msgID] = mkdir(output_folder);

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

%% Define Region of Interest
roi_dims = [emit_aperture.xc_min,emit_aperture.xc_max;receive_aperture.yc_min,receive_aperture.yc_max;.025,.02575];
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Image Generation model
% define angles
N_angles_temp = 3;
theta_min_temp=-4*pi/180;
theta_max_temp=-theta_min_temp;
angles = linspace(theta_min_temp,theta_max_temp,N_angles_temp);

% define zs
k_downsample_precalculated = max(1,floor(fs_F2/2/f0));
dz_precalculated = (c/2/fs_F2)*k_downsample_precalculated;
dz_desired = dz_precalculated/k_downsample_desired;
zs = roi_dims(3,1):dz_desired:roi_dims(3,2);

% define xs
xs_RHS = 0:receive_aperture.dx:(roi_dims(1,2)+receive_aperture.dx);
xs_LHS = flip(-xs_RHS);
xs = [xs_LHS, xs_RHS(2:end)];
xs = xs(xs>=roi_dims(1,1) & xs<=roi_dims(1,2));
fprf = 16000;
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2,fprf);

% define frame rate (slow-time)
N_angles_theoretical = N_angles_temp;
f_t = fprf/N_angles_theoretical;
T_t = 1/f_t;

% define time vector
f_ls_min_desired = 100;
Totaltimeneeded = 1/f_ls_min_desired;
n_slowTimeSteps = (Totaltimeneeded/T_t)+1;
time = [0,T_t*n_slowTimeSteps,T_t];
ts = time(1):time(3):time(2);

% create Field II model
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
f_range = [100,500];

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

% Choose Mayo sample
mu1 = 25; % kPa - elastic modulus
mu2 = 0; % Pa-s - viscosity
sample_indices = find((metadata_T.elasVal == mu1) & (metadata_T.viscVal == mu2));
if isempty(sample_indices)
    error('No samples found with mu1=%g kPa and mu2=%g Pa-s', mu1, mu2);
end
sample_no = sample_indices(1);
fprintf('Using sample %d with μ₁=%g kPa, μ₂=%g Pa·s\n', sample_no, mu1, mu2);


%% Test 1: Vary x_mask_lims inner boundaries
fprintf('\n=== Test 1: Varying x_mask_lims inner boundaries ===\n');

% Define range of inner boundary magnitudes to test
inner_boundary_mags = [0.002,0.004,0.006,0.008,0.010,0.012]; % meters
N_boundaries = length(inner_boundary_mags);

% Storage for results
boundary_results = struct();
boundary_results.inner_mags = inner_boundary_mags;
boundary_results.l2_norms = zeros(N_boundaries, 1);
boundary_results.dispersion_curves = cell(N_boundaries, 1);
boundary_results.frequencies = cell(N_boundaries, 1);

for bound_idx = 1:N_boundaries
    inner_mag = inner_boundary_mags(bound_idx);
    fprintf('Testing inner boundary magnitude: %.3f m\n', inner_mag);

    % Modify FFT model mask
    fft_mdl.x_mask_lims = [-Inf,-inner_mag,inner_mag,Inf];

    % pack models and solve
    submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
    experiment_mdl = model_SuperModel(submodels);
    data_in.V = dataset(:,:,sample_no); 
    data_in.verbose = 0;
    experiment_mdl = experiment_mdl.solve(data_in);

    % Extract results
    dispersion_mdl_out = experiment_mdl.getSubmodel('model_DispersionCurve');
    c_dispersion = dispersion_mdl_out.data_out.c_dispersion;
    fft_mdl_out = experiment_mdl.getSubmodel('model_FFT');
    f_ls = fft_mdl_out.data_out.f_ls;

    % Filter to frequency range of interest
    freq_mask = (f_ls >= f_range(1)) & (f_ls <= f_range(2));
    f_filtered = f_ls(freq_mask);
    c_filtered = c_dispersion(freq_mask);

    % Calculate L2 norm of slope
    if length(f_filtered) > 1
        slopes = diff(c_filtered) ./ diff(f_filtered);
        l2_norm_slope = norm(slopes, 2);
    else
        l2_norm_slope = NaN;
    end

    % Store results
    boundary_results.l2_norms(bound_idx) = l2_norm_slope;
    boundary_results.dispersion_curves{bound_idx} = c_dispersion;
    boundary_results.frequencies{bound_idx} = f_ls;
    boundary_results.vm_kspace{bound_idx} = fft_mdl_out.data_out.vm_kspace;
    boundary_results.k_ls{bound_idx} = fft_mdl_out.data_out.k_ls;
    boundary_results.f_ls{bound_idx} = fft_mdl_out.data_out.f_ls;

    fprintf('  L2 norm of slope: %.6f\n', l2_norm_slope);
end

%% Plot Test 1 Results
fprintf('\n=== Generating Test 1 Plots ===\n');

% Figure 1: L2 norm vs inner boundary magnitude
figure(1);
clf;
plot(boundary_results.inner_mags*1000, boundary_results.l2_norms, 'bo-', 'LineWidth', 2, 'MarkerSize', 8);
xlabel('Inner Boundary Magnitude (mm)');
ylabel('L2 Norm of Dispersion Curve Slope');
title(sprintf('Dispersion Curve Smoothness vs x\\_mask\\_lims Inner Boundary\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));
grid on;
[min_val, min_idx] = min(boundary_results.l2_norms);
hold on;
plot(boundary_results.inner_mags(min_idx)*1000, min_val, 'ro', 'MarkerSize', 12, 'LineWidth', 3);
text(boundary_results.inner_mags(min_idx)*1000, min_val, sprintf('  Min: %.6f', min_val), ...
     'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
hold off;

% Figure 3: Dispersion curves comparison - x_mask_lims effect
figure(3);
clf;
colors = lines(N_boundaries);
for i = 1:N_boundaries
    plot(boundary_results.frequencies{i}, boundary_results.dispersion_curves{i}, ...
         'Color', colors(i,:), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('Inner: %.1f mm', boundary_results.inner_mags(i)*1000));
    hold on;
end
xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
title(sprintf('Dispersion Curves: x\\_mask\\_lims Inner Boundary Effect\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));
xlim(f_range);
ylim([0 12]);
legend('show', 'Location', 'best');
grid on;
hold off;

% Figure 7: k-space velocity comparison - x_mask_lims effect
figure(7);
clf;
for i = 1:N_boundaries
    subplot(2,3,i);
    imagesc(boundary_results.f_ls{i}, boundary_results.k_ls{i}, abs(boundary_results.vm_kspace{i}));
    axis xy;
    colorbar;
    title(sprintf('Inner: %.1f mm', boundary_results.inner_mags(i)*1000));
    xlabel('Frequency (Hz)');
    ylabel('Wavenumber (rad/m)');
    xlim(f_range);
    ylim([0 500]);
end
sgtitle(sprintf('k-space Velocity Magnitude: x_{mask_lims} Effect\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));

% Save Test 1 Results
save(fullfile(output_folder, 'test1_boundary_results.mat'), 'boundary_results', 'mu1', 'mu2', 'f_range');
print(figure(1), fullfile(output_folder, 'l2norm_vs_inner_boundary.png'), '-dpng', '-r300');
print(figure(3), fullfile(output_folder, 'dispersion_curves_boundary_effect.png'), '-dpng', '-r300');
print(figure(7), fullfile(output_folder, 'kspace_boundary_effect.png'), '-dpng', '-r300');

fprintf('Test 1 complete. Results saved.\n');

%% Test 2: Vary x sampling rate
fprintf('\n=== Test 2: Varying x sampling rate ===\n');

% Define x sampling factors to test (multipliers of baseline sampling)
x_sampling_factors = [1, 4]; % 1 = baseline
N_sampling = length(x_sampling_factors);

% Storage for results
sampling_results = struct();
sampling_results.factors = x_sampling_factors;
sampling_results.l2_norms = zeros(N_sampling, 1);
sampling_results.dispersion_curves = cell(N_sampling, 1);
sampling_results.frequencies = cell(N_sampling, 1);
sampling_results.num_x_points = zeros(N_sampling, 1);

for samp_idx = 1:N_sampling
    factor = x_sampling_factors(samp_idx);
    fprintf('Testing x sampling factor: %.1f\n', factor);

    % Create modified x sampling
    if factor == 1
        xs_test = xs;
    else
        dx_new = receive_aperture.dx / factor;
        xs_RHS_new = 0:dx_new:(roi_dims(1,2)+dx_new);
        xs_LHS_new = flip(-xs_RHS_new);
        xs_test = [xs_LHS_new, xs_RHS_new(2:end)];
        xs_test = xs_test(xs_test>=roi_dims(1,1) & xs_test<=roi_dims(1,2));
    end

    sampling_results.num_x_points(samp_idx) = length(xs_test);

    % Modify image generation model
    imgen_mdl.imgTq.xs = xs_test;

    % pack models and solve
    submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
    experiment_mdl = model_SuperModel(submodels);
    data_in.V = dataset(:,:,sample_no); 
    data_in.verbose = 0;
    experiment_mdl = experiment_mdl.solve(data_in);

    % Extract results
    dispersion_mdl_out = experiment_mdl.getSubmodel('model_DispersionCurve');
    c_dispersion = dispersion_mdl_out.data_out.c_dispersion;
    fft_mdl_out = experiment_mdl.getSubmodel('model_FFT');
    f_ls = fft_mdl_out.data_out.f_ls;

    % Filter to frequency range of interest
    freq_mask = (f_ls >= f_range(1)) & (f_ls <= f_range(2));
    f_filtered = f_ls(freq_mask);
    c_filtered = c_dispersion(freq_mask);

    % Calculate L2 norm of slope
    if length(f_filtered) > 1
        slopes = diff(c_filtered) ./ diff(f_filtered);
        l2_norm_slope = norm(slopes, 2);
    else
        l2_norm_slope = NaN;
    end

    % Store results
    sampling_results.l2_norms(samp_idx) = l2_norm_slope;
    sampling_results.dispersion_curves{samp_idx} = c_dispersion;
    sampling_results.frequencies{samp_idx} = f_ls;
    sampling_results.vm_kspace{samp_idx} = fft_mdl_out.data_out.vm_kspace;
    sampling_results.k_ls{samp_idx} = fft_mdl_out.data_out.k_ls;
    sampling_results.f_ls{samp_idx} = fft_mdl_out.data_out.f_ls;

    fprintf('  Number of x points: %d, L2 norm of slope: %.6f\n', length(xs_test), l2_norm_slope);
end

%% Plot Test 2 Results
fprintf('\n=== Generating Test 2 Plots ===\n');

% Figure 2: L2 norm vs x sampling factor
figure(2);
clf;
plot(sampling_results.factors, sampling_results.l2_norms, 'ro-', 'LineWidth', 2, 'MarkerSize', 8);
xlabel('X Sampling Factor (×baseline)');
ylabel('L2 Norm of Dispersion Curve Slope');
title(sprintf('Dispersion Curve Smoothness vs X Sampling Rate\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));
grid on;
[min_val, min_idx] = min(sampling_results.l2_norms);
hold on;
plot(sampling_results.factors(min_idx), min_val, 'bo', 'MarkerSize', 12, 'LineWidth', 3);
text(sampling_results.factors(min_idx), min_val, sprintf('  Min: %.6f', min_val), ...
     'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
hold off;

% Figure 4: Dispersion curves comparison - x sampling effect
figure(4);
clf;
colors = lines(N_sampling);
for i = 1:N_sampling
    plot(sampling_results.frequencies{i}, sampling_results.dispersion_curves{i}, ...
         'Color', colors(i,:), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('Factor: %.1f (N=%d)', sampling_results.factors(i), sampling_results.num_x_points(i)));
    hold on;
end
xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
title(sprintf('Dispersion Curves: X Sampling Rate Effect\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));
xlim(f_range);
ylim([0 12]);
legend('show', 'Location', 'best');
grid on;
hold off;

% Figure 8: k-space velocity comparison - x sampling effect
figure(8);
clf;
for i = 1:N_sampling
    subplot(1,N_sampling,i);
    imagesc(sampling_results.f_ls{i}, sampling_results.k_ls{i}, abs(sampling_results.vm_kspace{i}));
    axis xy;
    colorbar;
    title(sprintf('Factor: %.1f\n(N=%d)', sampling_results.factors(i), sampling_results.num_x_points(i)));
    xlabel('Frequency (Hz)');
    ylabel('Wavenumber (rad/m)');
    xlim(f_range);
    ylim([0 500]);
end
sgtitle(sprintf('k-space Velocity Magnitude: X Sampling Rate Effect\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));

% Save Test 2 Results
save(fullfile(output_folder, 'test2_sampling_results.mat'), 'sampling_results', 'mu1', 'mu2', 'f_range');
print(figure(2), fullfile(output_folder, 'l2norm_vs_x_sampling.png'), '-dpng', '-r300');
print(figure(4), fullfile(output_folder, 'dispersion_curves_sampling_effect.png'), '-dpng', '-r300');
print(figure(8), fullfile(output_folder, 'kspace_sampling_effect.png'), '-dpng', '-r300');

fprintf('Test 2 complete. Results saved.\n');

%% Test 3: Vary slow-time simulation length
fprintf('\n=== Test 3: Varying slow-time simulation length ===\n');

% Define absolute simulation times to test (in seconds)
simulation_times = [0.010, 0.018]; % 10ms and 20ms
N_time_factors = length(simulation_times);

% Storage for results
time_results = struct();
time_results.simulation_times = simulation_times;
time_results.l2_norms = zeros(N_time_factors, 1);
time_results.dispersion_curves = cell(N_time_factors, 1);
time_results.frequencies = cell(N_time_factors, 1);
time_results.num_time_points = zeros(N_time_factors, 1);

for time_idx = 1:N_time_factors
    sim_time = simulation_times(time_idx);
    fprintf('Testing simulation time: %.1f ms\n', sim_time*1000);
    
    % Calculate time vector for this simulation time
    ts_test = time(1):time(3):sim_time;
    
    time_results.num_time_points(time_idx) = length(ts_test);
    
    % Modify image generation model time
    imgen_mdl.ts = ts_test;
    
    % pack models and solve
    submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
    experiment_mdl = model_SuperModel(submodels);
    data_in.V = dataset(:,:,sample_no); 
    data_in.verbose = 0;
    experiment_mdl = experiment_mdl.solve(data_in);
    
    % Extract results
    dispersion_mdl_out = experiment_mdl.getSubmodel('model_DispersionCurve');
    c_dispersion = dispersion_mdl_out.data_out.c_dispersion;
    fft_mdl_out = experiment_mdl.getSubmodel('model_FFT');
    f_ls = fft_mdl_out.data_out.f_ls;
    
    % Filter to frequency range of interest
    freq_mask = (f_ls >= f_range(1)) & (f_ls <= f_range(2));
    f_filtered = f_ls(freq_mask);
    c_filtered = c_dispersion(freq_mask);
    
    % Calculate L2 norm of slope
    if length(f_filtered) > 1
        slopes = diff(c_filtered) ./ diff(f_filtered);
        l2_norm_slope = norm(slopes, 2);
    else
        l2_norm_slope = NaN;
    end
    
    % Store results
    time_results.l2_norms(time_idx) = l2_norm_slope;
    time_results.dispersion_curves{time_idx} = c_dispersion;
    time_results.frequencies{time_idx} = f_ls;
    time_results.vm_kspace{time_idx} = fft_mdl_out.data_out.vm_kspace;
    time_results.k_ls{time_idx} = fft_mdl_out.data_out.k_ls;
    time_results.f_ls{time_idx} = fft_mdl_out.data_out.f_ls;
    
    fprintf('  Number of time points: %d, L2 norm of slope: %.6f\n', length(ts_test), l2_norm_slope);
end

%% Plot Test 3 Results
fprintf('\n=== Generating Test 3 Plots ===\n');

% Figure 5: L2 norm vs simulation time
figure(5);
clf;
plot(time_results.simulation_times*1000, time_results.l2_norms, 'go-', 'LineWidth', 2, 'MarkerSize', 8);
xlabel('Simulation Time (ms)');
ylabel('L2 Norm of Dispersion Curve Slope');
title(sprintf('Dispersion Curve Smoothness vs Simulation Time Length\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));
grid on;
[min_val, min_idx] = min(time_results.l2_norms);
hold on;
plot(time_results.simulation_times(min_idx)*1000, min_val, 'bo', 'MarkerSize', 12, 'LineWidth', 3);
text(time_results.simulation_times(min_idx)*1000, min_val, sprintf('  Min: %.6f', min_val), ...
     'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
hold off;

% Figure 6: Dispersion curves comparison - simulation time effect
figure(6);
clf;
colors = lines(N_time_factors);
for i = 1:N_time_factors
    plot(time_results.frequencies{i}, time_results.dispersion_curves{i}, ...
         'Color', colors(i,:), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('%.1f ms (N=%d)', time_results.simulation_times(i)*1000, time_results.num_time_points(i)));
    hold on;
end
xlabel('Frequency (Hz)');
ylabel('Phase Velocity (m/s)');
title(sprintf('Dispersion Curves: Simulation Time Length Effect\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));
xlim(f_range);
ylim([0 12]);
legend('show', 'Location', 'best');
grid on;
hold off;

% Figure 9: k-space velocity comparison - simulation time effect
figure(9);
clf;
for i = 1:N_time_factors
    subplot(1,N_time_factors,i);
    imagesc(time_results.f_ls{i}, time_results.k_ls{i}, abs(time_results.vm_kspace{i}));
    axis xy;
    colorbar;
    title(sprintf('%.1f ms\n(N=%d)', time_results.simulation_times(i)*1000, time_results.num_time_points(i)));
    xlabel('Frequency (Hz)');
    ylabel('Wavenumber (rad/m)');
    xlim(f_range);
    ylim([0 500]);
end
sgtitle(sprintf('k-space Velocity Magnitude: Simulation Time Length Effect\nμ₁=%.0f kPa, μ₂=%.1f Pa·s', mu1, mu2));

% Save Test 3 Results
save(fullfile(output_folder, 'test3_time_results.mat'), 'time_results', 'mu1', 'mu2', 'f_range');
print(figure(5), fullfile(output_folder, 'l2norm_vs_simulation_time.png'), '-dpng', '-r300');
print(figure(6), fullfile(output_folder, 'dispersion_curves_time_effect.png'), '-dpng', '-r300');
print(figure(9), fullfile(output_folder, 'kspace_time_effect.png'), '-dpng', '-r300');

fprintf('Test 3 complete. Results saved.\n');

%% End program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end

fprintf('\nDispersion jumpiness analysis complete!\n');