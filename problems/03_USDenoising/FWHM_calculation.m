% Daniel Michael - ddm42
%
% Purpose: generate samples for US denoising project
clc; clear;

%% Variables
problem_filename = "Urban_Experiment";
% N_scat = 1;
k_downsample_desired = 10; % << He wanted finer gridding.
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

% N_pixels_z = 16;
% N_pixels_x = 16;
% Dz = 2.96e-3; % .003
% Dx = 1.28e-2; % .0128
% Dz = N_pixels_z*dz_precalculated; % .003
% Dx = N_pixels_x*receive_aperture.dx; % .0128
roi_dims = [-.004,.004;receive_aperture.yc_min,receive_aperture.yc_max;.024,.028]; % m
% N_scat = 50;
% scat_std = 1;
% scat_mean = 0;
scatterer_pos = [0 0 .025];
roi = roi_UserDefined(scatterer_pos,1,roi_dims);

%% Image Generation model
% % define angles
N_angles_temp = 5; 
theta_min_temp= -15*pi/180;
theta_max_temp=-theta_min_temp;
angles = linspace(theta_min_temp,theta_max_temp,N_angles_temp);

% define zs
zs = roi_dims(3,1):dz_desired:roi_dims(3,2);

% define xs
% xs = linspace(receive_aperture.xc_min,receive_aperture.xc_max,receive_aperture.no_ele);
% xs = -receive_aperture.no_ele/2:1:receive_aperture.no_ele/2;
% xs = xs*receive_aperture.dx; % << he wanted finer gridding
% xs = xs(xs>=roi_dims(1,1) & xs<=roi_dims(1,2));
xs = linspace(roi_dims(1,1),roi_dims(1,2),2000);
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2);

% define frame rate (slow-time)
% fprf = 1000; % [Hz] : good estimate for frame rate fprf=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
fprf = 1200; % causes dispersion curve domain to equal [0,600]Hz like Urban's paper
Tprf = 1/fprf; % seconds

% define time vector
% n_slowTimeSteps = 0; 
% time = [0,Tprf*n_slowTimeSteps,Tprf]; % time=[t_i,t_f,dt]
% ts = time(1):time(3):time(2);
ts = 0;

% create Field II model
verbose=1;
imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,ts,verbose);

%% IQ demodulation
fdemod = f0; % fdemod
iqdemod_mdl = model_IQdemod(fdemod);

%% Mechanics Model - Samples of Waves
velocity = 1/1000; % m/s
dsp_fcn = dsp_ConstantVelocity(velocity);
mechanics_mdl = model_dsp();

%% SuperModel
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl};%,atcr_mdl};%,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.dsp_fcn = dsp_fcn; 
experiment_mdl = experiment_mdl.solve(data_in);
data_out = experiment_mdl.data_out;

% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};
iqdemod_mdl = submodels{3};
% atcr_mdl = submodels{4};

k_downsample = iqdemod_mdl.data_out.k_downsample;
IQ = iqdemod_mdl.data_out.IQ;
RF = data_out.RF;
xs = imgen_mdl.data_out.xs;
zs = imgen_mdl.data_out.zs;
delay = 0;

%% Visualize B_mode image
figure(2)
DR = 60; % dynamic range (dB)
iqdemod_mdl.visualize_images(imgen_mdl.data_out.xs,imgen_mdl.ts,delay)
% save(strcat(data_folder,problem_filename),"IQ","xs","zs","RF","zs_RF")

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end

%% Calculate FWHM
% Assuming 'IQ' is your IQ image matrix
% 'xs' and 'zs' are vectors containing the x and z coordinates respectively

% Coordinates of the PSF center (you may need to determine this)
IQ = abs(data_out.IQ);
xs = data_out.xs;
zs = iqdemod_mdl.data_out.zs;

% Extract axial profile (along z) at psf_x
[zc_idx,xc_idx] = find(IQ==max(IQ(:)));
axial_profile = IQ(:, xc_idx);

% Extract lateral profile (along x) at psf_z
lateral_profile = IQ(zc_idx, :);

% Calculate FWHM in axial direction
fwhm_axial = calculate_fwhm(axial_profile, zs);

% Calculate FWHM in lateral direction
fwhm_lateral = calculate_fwhm(lateral_profile, xs);

% Calculate resolution cell area
res_cell_area = pi/4*fwhm_lateral*fwhm_axial;

% Calculate image area
xs = data_out.xs;
zs = data_out.zs;
Dx = max(xs)-min(xs);
Dz = max(zs)-min(zs);
img_area = Dx*Dz;

% Calculate number of resolution cells
N_cells = img_area/res_cell_area;

% Calculate number of scatterers needed
N_scat_required = N_cells*11;

% Display results
fprintf('FWHM Axial (z): %.4e m\n', fwhm_axial);
fprintf('FWHM Lateral (x): %.4e m\n', fwhm_lateral);
fprintf('resolution cell area: %.4e m^2\n', res_cell_area);
fprintf('image area: %.4e m^2\n', img_area);
fprintf('number of image cells: %.4e\n', N_cells);
fprintf('number of scatterers required for FDS: %.4e\n', N_scat_required);

% Calculate scatterers/area ratio
scat_per_area = 11/res_cell_area; % (scatterers/m^2)
fprintf('number of scatterers required per area (m^2): %.4e\n', scat_per_area);
% output: number of scatterers required per area (m^2): 1.3103e+08

%% View vertical image line
figure(3)
s = IQ(:,xc_idx,1);
s=s/max(s);
plot(zs,s)
title("Normalized Vertical Image Line")
xlabel('depth [m]')
ylabel('Normalized response')

%% View horizontal image line
figure(4)
s = IQ(zc_idx,:,1);
s=s/max(s);
plot(xs,s)
title("Normalized Horizontal Image Line")
xlabel('x-position along transducer [m]')
ylabel('Normalized response')





%% Function to calculate FWHM
function fwhm = calculate_fwhm(profile, coords)
    max_val = max(profile);
    half_max = max_val / 2;
    % Find indices where the profile crosses half max
    indices = find(profile >= half_max);
    fwhm = coords(indices(end)) - coords(indices(1));
end














