% Daniel Michael - ddm42
%
% Purpose: generate samples for US denoising project
clc; clear;

%% Variables
problem_filename = "USDenoising_DataGen";
N_scat = 5000;
k_downsample_desired = 3;
seed = 43;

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
% % calculate dz related variables
% k_downsample_desired = 2; % check if this was the final k_downsample
k_downsample_precalculated = max(1,floor(fs_F2/2/f0));
dz_precalculated = (c/2/fs_F2)*k_downsample_precalculated;
dz_desired = dz_precalculated/k_downsample_desired;

N_pixels_z = 64;
N_pixels_x = 64;
Dz = N_pixels_z*dz_precalculated; % .003
% Dx = N_pixels_x*receive_aperture.dx; % .0128
Dx = (N_pixels_x-1)*dz_precalculated; % 

% calculate additional depth (required for vm to be proper length)
Zwin = 6; % make sure this is > max_displacement_pixels
add_depth = (Zwin-1)*dz_precalculated;

% define roi
roi_dims = [-Dx/2,Dx/2;receive_aperture.yc_min,receive_aperture.yc_max;.025-Dz/2-add_depth/2,.025+Dz/2+add_depth/2]; % m
% N_scat = 50;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Image Generation model
% % define angles
N_angles_temp = 5; 
theta_min_temp=-15*pi/180;
theta_max_temp=-theta_min_temp;
angles = linspace(theta_min_temp,theta_max_temp,N_angles_temp);

% define zs
zs = roi_dims(3,1):dz_desired:roi_dims(3,2);

% define xs
% xs = linspace(receive_aperture.xc_min,receive_aperture.xc_max,receive_aperture.no_ele);
% xs = -receive_aperture.no_ele/2:1:receive_aperture.no_ele/2;
% xs = xs*receive_aperture.dx;
% xs = xs(xs>=roi_dims(1,1) & xs<=roi_dims(1,2));
xs = roi_dims(1,1):dz_precalculated:roi_dims(1,2);
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2);

% define frame rate (slow-time)
% fprf = 1000; % [Hz] : good estimate for frame rate fprf=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
fprf = 1200; % causes dispersion curve domain to equal [0,600]Hz like Urban's paper
Tprf = 1/fprf; % seconds

% define time vector
n_slowTimeSteps = 3; % number of B-mode image time steps
time = [Tprf*(-1),Tprf*(n_slowTimeSteps-2),Tprf]; % time=[t_i,t_f,dt]
ts = time(1):time(3):time(2);

% create Field II model
verbose=1;
imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,ts,verbose);

%% IQ demodulation
fdemod = f0; % fdemod
iqdemod_mdl = model_IQdemod(fdemod);

%% Autocorrelation
Twin = 2;
% Zwin = 6; % make sure this is > max_displacement_pixels
MedFiltFlag = 0;
TemporalFilter = 0;
SpatialMedianFilter = 0;
atcr_mdl = model_Autocorrelation(c,fprf,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);

%% 2D FFT
fft_mdl = model_FFT(.010,.0103);

%% Dispersion Curve
p = 4;
dispersion_mdl = model_DispersionCurve(p);

%% Mechanics Model - Samples of Waves
% spatial waves
ratio_w_Nyquist_frequency = 1/10;
dz_temp = dz_precalculated; % should be 4.62e-5. The dz for the downsampled image
dx_temp = xs(2)-xs(1);
f_space_min = min(1/dx_temp,1/dz_temp); % samples/m
k = f_space_min*(2*pi)/2*ratio_w_Nyquist_frequency; % rad/m

% temporal waves
w = fprf*(2*pi)/20; % rad/s
phi = pi/4;
varphi = 0;
atcr_range_upper_bound = c*fprf/fdemod/8;
u_amp = (1/2)*atcr_range_upper_bound*Tprf; % v_max*dt = v_max*Tprf

% mechanics model
dsp_fcn = dsp_PlaneWave(w,k,phi,u_amp,varphi);
mechanics_mdl = model_dsp();
mechanics_mdl.dsp_fcn = dsp_fcn;

%% SuperModel
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl};%,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.dsp_fcn = dsp_fcn; 
experiment_mdl = experiment_mdl.solve(data_in);
data_out = experiment_mdl.data_out;

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end

%% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};

k_downsample = iqdemod_mdl.data_out.k_downsample;

%% Visualize displacements
delay = 0.25; % seconds
figure(1)
dsp_obj = mechanics_mdl.data_out.dsp_fcn;
dsp_obj.visualize_time(imgen_mdl.data_out.positions,imgen_mdl.ts,delay)

%% Visualize theoretical velocities
figure(2)
flip_sign_bool=1;
vm_t = mechanics_mdl.visualize_velocities(data_out.xs,data_out.zs,data_out.ts(1),delay,flip_sign_bool);
lims = clim;

%% Visualize images
figure(3)
DR = 60; % dynamic range (dB)
log_scale_bool = 1;
iqdemod_mdl.visualize_images(imgen_mdl.data_out.xs,imgen_mdl.ts,delay,log_scale_bool)
IQ = iqdemod_mdl.data_out.IQ;

%% View Received Signals between time steps
figure(4)
shift = 0;
iqdemod_mdl.visualize_signals_btwn_timesteps(shift);

%% Visualize velocities
figure(5)
delay=0;
atcr_mdl.visualize_velocities(data_out.zs, ...
    data_out.xs,data_out.ts,delay)
vm = data_out.vm;

% Calculate error
vm_n = reshape(normalize(vm(:)),64,64);
vm_t_n = reshape(normalize(vm_t(:)),64,64);
rel_err_vm = norm(vm_t_n-vm_n,"fro")/norm(vm_t_n,"fro"); % relative squared error?
title(sprintf("estimated velocity. N_{scat}=%d. err=||v_n-v_t_n||_F/||v_t_n||_F=%.1f%%",N_scat,100*rel_err_vm))
clim([lims(1) lims(2)])

%% Output N_scat_required

% based on the "RF image" spatial dimensions NOT the final velocity image
xs = imgen_mdl.data_out.xs;
zs = iqdemod_mdl.data_out.zs;

% calculate variables for US Denoising image
dx = xs(2)-xs(1);
dz = zs(2)-zs(1);
fs1 = 1/dx;
fs2 = 1/dz;
fprintf("dx = %.4e\n",dx)
fprintf("dz = %.4e\n",dz)
fprintf("fs1 = %.4e\n",fs1)
fprintf("fs2 = %.4e\n",fs2)

% calculate number of scatterers required for FDS (fully developed speckle)
Dx = xs(end)-xs(1);
Dz = zs(end)-zs(1);
img_area = Dz*Dx;
scat_per_area = 1.6467e+08; % (scatterers/m^2) <----- came from FWHM_calculation.m (simulation with one scatterer)
N_scat_required = scat_per_area*img_area;
fprintf("N_scat_required = %.4e\n",N_scat_required)














