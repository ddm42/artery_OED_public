% Daniel Michael - ddm42
%
% Purpose: Use dsp_ConstantWaveSpeed model with single wave at 5 m/s, 300 Hz
clc; clear;

%% Variables
problem_filename = fullfile("RectPhant", "ConstantWaveSpeed_OnePeriod");
N_scat = 1000;
k_downsample_desired = 3;
seed = 43;
save_bool = true; % Set to true to save figures and videos

%% Add Path
% Thinkpad
addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

% Create output folder
if save_bool
    output_folder = fullfile(data_folder, problem_filename);
    [status,msg,msgID] = mkdir(output_folder);
end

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
focus=[0 0 1000]; % Initial focal point [m]
N_elements = param.Nelements;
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

%% Define Region of Interest (random) - set to 16.7 mm in x direction for periodic domain
roi_x_center = 0; % m (centered)
roi_x_length = 33.4e-3; % m (16.7 mm for periodic domain)
roi_dims = [-roi_x_length/2,roi_x_length/2;receive_aperture.yc_min,receive_aperture.yc_max;.025,.02575]; % m
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Mechanics model using model_dsp with dsp_ConstantWaveSpeed
c_shear = 5; % m/s - shear wave speed
Xc = [0 0 0]; % wave center
frequencies = 300; % Hz - single frequency
max_displacement = 1e-5; % m - maximum displacement
travel_bool = 0; % waves travel from central point

% Create the displacement function
dsp_fcn = dsp_ConstantWaveSpeed(c_shear, Xc, frequencies, max_displacement, travel_bool);

% Create mechanics model using model_dsp
mechanics_mdl = model_dsp();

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
xs_RHS = 0:receive_aperture.dx:(roi_dims(1,2)+receive_aperture.dx); % RHS of ROI
xs_LHS = flip(-xs_RHS);
xs = [xs_LHS, xs_RHS(2:end)];
xs = xs(xs>=roi_dims(1,1) & xs<=roi_dims(1,2));
fprf = 16000; % [Hz] pulse repetition frequency
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2,fprf);

% define frame rate (slow-time)
N_angles_theoretical = N_angles_temp;
f_t = fprf/N_angles_theoretical; % slow-time frequency
T_t = 1/f_t; % seconds

% define time vector - set to exactly one period (10 ms)
Totaltimeneeded = 10e-3; % s (10 ms = one period for periodic domain)
n_slowTimeSteps = (Totaltimeneeded/T_t)+1;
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
x_mask_lims = [-Inf,Inf];
x_mask_vals = 1;

fft_mdl = model_NUFFT(z_min_fft,z_max_fft,QuadrantFilter,x_res_factor, ...
                t_res_factor,x_mask_lims,x_mask_vals);

%% Dispersion Model
dispersion_mdl = model_DispersionCurve();
f_range = [100,500]; % Hz

%% SuperModel
% pack models and solve
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.dsp_fcn = dsp_fcn; % Pass the displacement function to the mechanics model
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

%% Visualize displacements
delay = 0.001; % seconds
figure(1)
dsp_obj = mechanics_mdl.data_out.dsp_fcn;
dsp_obj.visualize_time(imgen_mdl.data_out.positions,imgen_mdl.ts,delay)
if save_bool
    print(gcf, fullfile(output_folder, 'displacements.png'), '-dpng', '-r300');
end

%% Visualize theoretical velocities
% figure(2)
% dsp_obj = mechanics_mdl.data_out.dsp_fcn;
% dsp_obj.visualize_spacetime(imgen_mdl.data_out.xs,atcr_mdl.data_out.ts)

%% Visualize images
figure(3)
DR = 60; % dynamic range (dB)
log_scale_bool = 0;
iqdemod_mdl.visualize_images(imgen_mdl.data_out.xs,imgen_mdl.ts,delay,log_scale_bool)
if save_bool
    print(gcf, fullfile(output_folder, 'images.png'), '-dpng', '-r300');
end

%% View Received Signals between time steps
figure(4)
shift = 0;
iqdemod_mdl.visualize_signals_btwn_timesteps(shift);
if save_bool
    print(gcf, fullfile(output_folder, 'received_signals.png'), '-dpng', '-r300');
end

%% Visualize velocities
figure(5)
atcr_mdl.visualize_velocities(iqdemod_mdl.data_out.zs, ...
    imgen_mdl.data_out.xs,imgen_mdl.ts,delay)
title("Observed Particle Velocities (final timestep)")
if save_bool
    print(gcf, fullfile(output_folder, 'observed_velocities_final.png'), '-dpng', '-r300');
end

%% Visualize spacetime velocities
figure(6)
fft_mdl.visualize_spacetime();
title("Observed Particle Velocities")
if save_bool
    print(gcf, fullfile(output_folder, 'spacetime_velocities.png'), '-dpng', '-r300');
end

%% Visualize kspace velocities
figure(7)
fft_mdl.visualize_kspace();
ylim([0 400])
xlim(f_range)
if save_bool
    print(gcf, fullfile(output_folder, 'kspace_velocities.png'), '-dpng', '-r300');
end

%% Visualize dispersion curve
figure(8)
dispersion_mdl.visualize_dispersion_curve();
hold on

% calculate theoretical dispersion curve
f_ls = dispersion_mdl.data_out.f_ls;
w_ls = 2*pi*(f_ls)'; % column vector
c_p_theoretical = c_shear * ones(size(f_ls)); % constant wave speed

% plot theoretical dispersion curve
plot(f_ls,c_p_theoretical)
title("Dispersion Curve")
ylim([1 10])
xlim(f_range)
legend('estimated','theoretical')
hold off
if save_bool
    print(gcf, fullfile(output_folder, 'dispersion_curve.png'), '-dpng', '-r300');
end

%% Create video of theoretical particle velocities over time
figure(9)
% Set up video writer for theoretical velocities
if save_bool
    video_filename_theoretical = fullfile(output_folder, 'theoretical_velocities.avi');
else
    video_filename_theoretical = 'theoretical_velocities.avi';
end
v_theoretical = VideoWriter(video_filename_theoretical);
v_theoretical.FrameRate = 10; % frames per second
open(v_theoretical);

% Get theoretical velocity data using model_dsp method
flip_sign_bool = false;
vm_theoretical = mechanics_mdl.get_velocities(imgen_mdl.data_out.xs, iqdemod_mdl.data_out.zs, imgen_mdl.ts, flip_sign_bool);
xs_plot = imgen_mdl.data_out.xs;
zs_plot = iqdemod_mdl.data_out.zs;
ts_plot = imgen_mdl.ts;

% Create video frames for theoretical velocities
for t_idx = 1:length(ts_plot)
    clf;
    
    % Plot theoretical velocity field at current time
    imagesc(xs_plot*1000, zs_plot*1000, vm_theoretical(:,:,t_idx));
    colorbar;
    colormap('jet');
    set(gca, 'YDir', 'reverse');
    
    % Set axis properties
    xlabel('Lateral Position (mm)');
    ylabel('Axial Position (mm)');
    title(sprintf('Theoretical Particle Velocities at t = %.3f s (f = %d Hz, c = %.1f m/s)', ...
        ts_plot(t_idx), frequencies, c_shear));
    
    % Set consistent color limits across all frames
    if t_idx == 1
        clim_vals_theoretical = caxis;
    else
        caxis(clim_vals_theoretical);
    end
    
%     axis equal tight;
    
    % Capture frame
    frame = getframe(gcf);
    writeVideo(v_theoretical, frame);
end

% Close video file
close(v_theoretical);
fprintf('Theoretical velocity video saved as: %s\n', video_filename_theoretical);

%% Create video of observed particle velocities over time
figure(10)
% Set up video writer for observed velocities
if save_bool
    video_filename_observed = fullfile(output_folder, 'observed_velocities.avi');
else
    video_filename_observed = 'observed_velocities.avi';
end
v_observed = VideoWriter(video_filename_observed);
v_observed.FrameRate = 10; % frames per second
open(v_observed);

% Get observed velocity data
vm_observed = atcr_mdl.data_out.vm;

% Create video frames for observed velocities
for t_idx = 1:size(vm_observed,3)
    clf;
    
    % Plot observed velocity field at current time
    imagesc(xs_plot*1000, zs_plot*1000, vm_observed(:,:,t_idx));
    colorbar;
    colormap('jet');
    set(gca, 'YDir', 'reverse');
    
    % Set axis properties
    xlabel('Lateral Position (mm)');
    ylabel('Axial Position (mm)');
    title(sprintf('Observed Particle Velocities at t = %.3f s (f = %d Hz, c = %.1f m/s)', ...
        atcr_mdl.data_out.ts(t_idx), frequencies, c_shear));
    
    % Set consistent color limits across all frames
    if t_idx == 1
        clim_vals_observed = caxis;
    else
        caxis(clim_vals_observed);
    end
    
%     axis equal tight;
    
    % Capture frame
    frame = getframe(gcf);
    writeVideo(v_observed, frame);
end

% Close video file
close(v_observed);
fprintf('Observed velocity video saved as: %s\n', video_filename_observed);

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end