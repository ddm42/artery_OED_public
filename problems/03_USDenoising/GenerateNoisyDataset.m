% Daniel Michael - ddm42
%
% Purpose: generate samples for US denoising project
clc; clear;

%% Variables
save_bool = true;
problem_filename = "03_USDenoising_GenerateNoisyDataset";
N_scat = 5000;
k_downsample_desired = 3;
seed = 43;

%% Add Path
% Thinkpad
% addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
% addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
% data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

% % Macbook Air
% addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
% addpath("/Users/ddm42/gitRepos/FieldII/m_files/")
% data_folder = '/Users/ddm42/Library/CloudStorage/GoogleDrive-defensedaniel@gmail.com/My Drive/1_Work-Duke-Research/Artery_Research/data/artery_OED/';

% % iomechlab cluster
addpath(genpath("/home/ddm42/artery_OED/"))
addpath("/home/ddm42/FieldII/")
data_folder = '/data/ddm42/artery_OED/';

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
xs = roi_dims(1,1):dz_precalculated:roi_dims(1,2);
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2);

% define frame rate (slow-time)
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

%% Mechanics Model - Samples of Waves
% spatial waves
ratio_w_Nyquist_frequency = 1/10;
dz_temp = dz_precalculated; % should be 4.62e-5. The dz for the downsampled image
dx_temp = xs(2)-xs(1);
f_space_min = min(1/dx_temp,1/dz_temp); % samples/m
k = f_space_min*(2*pi)/2*ratio_w_Nyquist_frequency; % rad/m

% temporal waves
w = fprf*(2*pi)/20; % rad/s
phi = pi/4; % rad - shear wave motion angle
varphi = 0; % rad - phase angle
atcr_range_upper_bound = c*fprf/fdemod/8;
u_amp = (1/2)*atcr_range_upper_bound*Tprf; % v_max*dt = v_max*Tprf

% mechanics model
dsp_fcn = dsp_PlaneWave(w,2*pi*k,phi,u_amp,varphi);
mechanics_mdl = model_dsp();
mechanics_mdl.dsp_fcn = dsp_fcn;

%% SuperModel
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl};
experiment_mdl = model_SuperModel(submodels);

data_in.verbose = 0;
data_in.dsp_fcn = dsp_fcn; 
experiment_mdl = experiment_mdl.solve(data_in);
data_out = experiment_mdl.data_out;

% unpack models
submodels = experiment_mdl.submodels;
k_downsample = data_out.k_downsample;
xs = data_out.xs;
zs = data_out.zs;
pixel_dx = xs(2)-xs(1);
pixel_dz = zs(2)-zs(1);
N_pixels_x = length(xs);
N_pixels_z = length(zs);
img_dx = xs(end)-xs(1);
img_dz = zs(end)-zs(1);
A_img = img_dz*img_dx;
d_zwin = Zwin*pixel_dz;

%% Generate Samples
% set the random seed
rng("default")

rng("shuffle")
% rng(seed)

% generate samples
N_samples = 500;
k_max = 1/20/max(pixel_dx,pixel_dz); % cycles/m
k_min = 1/min(img_dx,img_dz); % cycles/m
u_max1 = c*fprf/8/w/f0;
u_max2 = d_zwin/(sin(w*Tprf+pi/4)-sin(pi/4));
u_max = (1/5)*min(u_max1,u_max2);
u_min = u_max/10;

k_ls = rand(N_samples,1)*(k_max-k_min)+k_min;
u_ls = rand(N_samples,1)*(u_max-u_min)+u_min;
phi_ls = rand(N_samples,1)*(2*pi);
varphi_ls = rand(N_samples,1)*(2*pi);

% sample roi_seeds
roi_seeds = randi(intmax,N_samples,1);

%% Generate Dataset
flip_sign_bool=1;
V_theoretical = zeros(N_pixels_z,N_pixels_x,N_samples);
V_estimated = zeros(N_pixels_z,N_pixels_x,N_samples);
[IQs1,IQs2,IQs3] = size(data_out.IQ);
IQ_observed = zeros(IQs1,IQs2,IQs3,N_samples);
for i=1:N_samples
    % define roi seed
    experiment_mdl.submodels{2}.roi.seed = roi_seeds(i);

    % define true displacement function
    dsp_fcn = dsp_PlaneWave(w,k_ls(i),phi_ls(i),u_ls(i),varphi_ls(i));

    % solve experimental model
    data_in.dsp_fcn = dsp_fcn; 
    experiment_mdl = experiment_mdl.solve(data_in);
    data_out = experiment_mdl.data_out;
    submodels = experiment_mdl.submodels;
    mechanics_mdl = submodels{1};


    % extract velocity images (true,estimated)
    V_theoretical(:,:,i) = mechanics_mdl.get_velocities(data_out.xs,data_out.zs,data_out.ts,flip_sign_bool);
    V_estimated(:,:,i) = data_out.vm;
    IQ_observed(:,:,:,i) = data_out.IQ;

end

%% Saving Data
if save_bool
    [status,msg,msgID] = mkdir(fullfile(data_folder,problem_filename));
    if status
    dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
        var_filename = sprintf('%s_%s',problem_filename,dateTimeString);
        save(fullfile(data_folder,problem_filename,var_filename))
        save(fullfile(data_folder,problem_filename,strcat(var_filename,'_OnlyDataset')), ...
            "V_estimated","V_theoretical","IQ_observed","xs","zs","N_samples","w","u_ls","phi_ls","varphi_ls","k_ls")
    else
        fprintf("%s\n",msg)
        fprintf(msgID)
    end
end

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end
















