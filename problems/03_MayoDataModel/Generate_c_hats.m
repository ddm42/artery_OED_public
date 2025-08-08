% Daniel Michael - ddm42
%
% Purpose: to solve the OED problem
clc; clear;

%% Variables
problem_filename = "MayoDataOED";
N_scat = 1000;
k_downsample_desired = 3;
seed = 43;
save_bool = true;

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
% data_folder = "E:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

%% Import Data
data_filename = "MayoDataOED_RF_ijl_combined_data_1_80_31_20250813_131019.mat";
data_path = fullfile(data_folder,problem_filename,data_filename);
matfileObj = matfile(data_path);
[~,~,~,N_mu,N_psi,N_theta] = size(matfileObj,'RF_all');
experimental_modelA = matfileObj.experimental_modelA;
% data_out = experimental_modelA.data_out;
angles_temp = matfileObj.angles;

%% Define System Variables
% Set field properties
fs_F2 = 100e6; % Sampling frequency [Hz]
c = 1540; % Speed of sound [m/s]

%% IQ demodulation
fdemod = experimental_modelA.data_out.fc; % fdemod [Hz]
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
z_min_fft = .0251;
z_max_fft = .0256;
x_padding_factor = 100; % zero padding factor used to increase spectrum resolution
t_padding_factor = 20; % zero padding factor used to increase spectrum resolution
fft_mdl = model_FFT(z_min_fft,z_max_fft,x_padding_factor,t_padding_factor);

%% Dispersion Model
dispersion_mdl = model_DispersionCurve();
f_range = [100,500]; % [min,max] Hz

%% Compare 2 parameter sets
% Define l_EC
c_hat_angles = [-4, 0, 4]; % experts use -4, 0, 4°
N_l = length(c_hat_angles);
lvec = zeros(1,N_l);
for i = 1:N_l
    lvec(i) = find(angles_temp==pi/180*c_hat_angles(i));
end

[c_hat_temp, c_p_temp, estimation_model,f_ls] = generate_C_hat(lvec,matfileObj,f_range,...
    iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl);

%% Saving Workspace
%make a string listing the angles
angles_str = sprintf('%g_', c_hat_angles);

if save_bool
    dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    var_filename = sprintf('%s_c_hat_%.0f_%.0f_%.0f_angles_%s_%s.mat',problem_filename,N_mu,N_psi,N_theta,angles_str,dateTimeString);
    save(fullfile(data_folder,problem_filename,var_filename),"lvec","c_hat_temp","c_p_temp","f_ls","estimation_model","angles_temp")
end
















