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
data_filename = "MayoDataOED_RF_ijl_combined_data_15_10_31_20250311.mat";
data_path = fullfile(data_folder,problem_filename,data_filename);
matfileObj = matfile(data_path);
[~,~,~,N_mu,N_psi,N_theta] = size(matfileObj,'RF_all');
experimental_modelA = matfileObj.experimental_modelA;
% data_out = experimental_modelA.data_out;
angles = matfileObj.angles;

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
x_padding_factor = 5; % zero padding factor used to increase spectrum resolution
t_padding_factor = 20; % zero padding factor used to increase spectrum resolution
fft_mdl = model_FFT(z_min_fft,z_max_fft,x_padding_factor,t_padding_factor);

%% Dispersion Model
p_dispersion = 4;
dispersion_mdl = model_DispersionCurve(p_dispersion);
f_range = [100,600]; % [min,max] Hz

%% Choose Optimality Criterion
optcrtcase = 1;
switch optcrtcase
    case 1 % EBR
        OptCrtHdl = @OptCrtEBR;
        OptCrtStr = "EBR";
        OptCrtClrbrLbl = "Empirical Bayes' Risk";
    case 2 % Variance
        OptCrtHdl = @OptCrtVariance;
        OptCrtStr = "Var";
        OptCrtClrbrLbl = "Variance";
    case 3 % relative EBR
        OptCrtHdl = @OptCrtRelEBR;
        OptCrtStr = "rEBR";
        OptCrtClrbrLbl = "Relative Empirical Bayes' Risk";
end

%% Solve OED problem
% 
% [optimal_params, opt_crt_vec, c_hat, c_p, map_LtoK, k_min, estimation_model] = optimizeGlobal_MayoData(matfileObj,f_range,...
%     OptCrtHdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl);
% 
% % Saving Workspace
% if save_bool
%     dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
%     var_filename = sprintf('%s_c_hat_%.0f_%.0f_%.0f_%s.mat',problem_filename,N_mu,N_psi,N_theta,dateTimeString);
%     save(fullfile(data_folder,problem_filename,var_filename),"c_hat","c_p","optimal_params","opt_crt_vec","map_LtoK","k_min","angles","estimation_model","OptCrtStr","OptCrtClrbrLbl")
% end

%% Solve OED problem (Greedy)
N_a = N_theta; % number of angles to solve for with greedy algorithm
[optimal_params, phi_hist, c_p, estimation_model] = optimizeGreedy_MayoData(matfileObj,f_range,N_a,...
    OptCrtHdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl);

% Saving Workspace
if save_bool
    dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    var_filename = sprintf('%s_phi_hist_greedy_%.0f_%.0f_%.0f_%s.mat',problem_filename,N_mu,N_psi,N_theta,dateTimeString);
    save(fullfile(data_folder,problem_filename,var_filename),"c_p","optimal_params","phi_hist","estimation_model","angles","OptCrtStr","OptCrtClrbrLbl")
end
















