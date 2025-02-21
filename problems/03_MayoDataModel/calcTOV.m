%% Purpose: to calculate values for dataset Table of Variables
clear; clc;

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

%% Load Data
% filename = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\plotting_N_scat_convergence\plotting_N_scat_convergence_NscatConvergence_20250226_180047.mat";
% load(filename);

%% Calculations
data_out = experiment_mdl.data_out;
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};

k_downsample = iqdemod_mdl.data_out.k_downsample;

%%
d_s_z = imgen_mdl.data_out.dz; % [m] sampling period in depth direction for B-mode image
f_s = c/2/d_s_z; % [Hz] sampling frequency in depth direction for B-mode image
t_s = 1/f_s; % [s] sampling period in depth direction for B-mode image
F_s = f_t; % [s] sampling frequency in "slow-time"
T_s = 1/F_s; % [s] sampling period in "slow-time"
f_c = f0; % [Hz] center frequency of used in simulation
lambda_c = c/f_c; % [m] wavelength associated with center frequency

zs = data_out.zs;
xs = data_out.xs;
ts = data_out.ts;
N_pixels_x = length(xs);
N_pixels_z = length(zs);
N_pixels_t = length(ts);
d_pixel_z = zs(2)-zs(1); % [m] pixel length in z-direction
d_pixel_x = xs(2)-xs(1); % [m] pixel length in x-direction
d_zwin = Zwin*d_pixel_z; % [m] signal length in depth direction for autocorrelation
d_img_x = (N_pixels_x-1)*d_pixel_x; % [m]
d_img_z = (N_pixels_z-1)*d_pixel_z; % [m]
d_img_t = (N_pixels_t-1)*F_s; % [s]
A_img = d_img_x*d_img_z; % [m^2]

omega = pi*F_s/10; % [rad/s] shear wave angular frequency
% N_samples; % number of samples generated
% k_min; % [cycles/m] minimum wave number
% k_max; % [cycles/m] maximum wave number
% u_max; % [m] max particle displacement amplitude
% u_min; % [m] min particle displacement amplitude
% v_max = omega*u_max; % [m] max particle velocity amplitude
% v_min = omega*u_min; % [m] min particle velocity amplitude

z_min = min(imgen_mdl.data_out.zs);
z_max = max(imgen_mdl.data_out.zs);


Zwin



















