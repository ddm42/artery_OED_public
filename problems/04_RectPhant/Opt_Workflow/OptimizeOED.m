% Daniel Michael - ddm42
%
% Purpose: to solve the OED problem
clc; clear;

%% Variables
problem_filename = "RectPhant";
k_downsample_desired = 3;
seed = 43;
save_bool = true;
data_folder = getDataFolder();

%% Import Data
data_filename = "MayoDataOED_RF_ijl_combined_data_1_80_31_20250813_131019.mat";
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

%% FFT Models
z_min_fft = .0251;
z_max_fft = .0256;
x_res_factor = 100; % factor used to increase spectrum resolution
t_res_factor = 20; % factor used to increase spectrum resolution
inner_bound_mag = 0;

% left motion
QuadrantFilter = 1;
x_mask_lims = [-Inf,-inner_bound_mag,Inf];
x_mask_vals = [1,0];
fft_mdlL = model_NUFFT(z_min_fft,z_max_fft,QuadrantFilter,x_res_factor, ...
                t_res_factor,x_mask_lims,x_mask_vals);

% right motion
QuadrantFilter = 2;
x_mask_lims = [-Inf,inner_bound_mag,Inf];
x_mask_vals = [0,1];
fft_mdlR = model_NUFFT(z_min_fft,z_max_fft,QuadrantFilter,x_res_factor, ...
                t_res_factor,x_mask_lims,x_mask_vals);

%% Dispersion Models
dspn_mdlL = model_DispersionMax();
dspn_mdlR = model_DispersionMax();
f_range = [100,600]; % Hz

%% Choose Optimality Criterion
OptCrtHdl = @OptCrtEBR;
OptCrtStr = "EBR";
OptCrtClrbrLbl = "Empirical Bayes' Risk";

%% Solve OED problem

[optimal_params, opt_crt_vec, c_hat, c_p, map_LtoK, k_min, estimation_model] = optimizeGlobal_MayoData(matfileObj,f_range,...
    OptCrtHdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl);

% Saving Workspace
if save_bool
    dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    var_filename = sprintf('%s_c_hat_global_%.0f_%.0f_%.0f_%s.mat',problem_filename,N_mu,N_psi,N_theta,dateTimeString);
    save(fullfile(data_folder,problem_filename,var_filename),"c_hat","c_p","optimal_params","opt_crt_vec","map_LtoK","k_min","angles","estimation_model","OptCrtStr","OptCrtClrbrLbl")
end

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
















