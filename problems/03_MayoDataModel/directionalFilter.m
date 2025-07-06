% Daniel Michael - ddm42
%
% Purpose: to test if a directional filter will remove the oscillatory
% behavior in the dispersion curve that we predict is caused by boundary
% conditions reflecting the shear waves in the phantom
clc; clear;

%% Variables
problem_filename = "MayoDataOED";
N_scat = 1000;
k_downsample_desired = 3;
seed = 43;
save_bool = true;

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
% data_folder = "E:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

%% Import Data
data_filename = "MayoDataOED_RF_ijl_combined_data_15_10_31_20250311.mat";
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
x_padding_factor = 5; % zero padding factor used to increase spectrum resolution
t_padding_factor = 20; % zero padding factor used to increase spectrum resolution
fft_mdl = model_FFT(z_min_fft,z_max_fft,x_padding_factor,t_padding_factor);
fft_mdl.QuadrantFilter = 2;

%% Dispersion Model
p_dispersion = 4;
dispersion_mdl = model_DispersionCurve(p_dispersion);
dispersion_mdl.flip_frequencies = 1;
dispersion_mdl.flip_dispersion = 1;
f_range = [100,600]; % [min,max] Hz

%% Compare 2 parameter sets
% Define l_EC
c_hat_angles = [2,15,-5,-14,10]; % experts use -4, 0, 4°
N_l = length(c_hat_angles);
lvec = zeros(1,N_l);
for l = 1:N_l
    lvec(l) = find(angles_temp==pi/180*c_hat_angles(l));
end

% [c_hat_temp, c_p_temp, estimation_model,f_ls] = generate_C_hat(lvec,matfileObj,f_range,...
%     iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl);

%% Solve
% function [c_hat, c_p, estimation_model, f_ls] = generate_C_hat(lvec,matfileObj,f_range,...
%     iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl)
% This function outputs c_hat for a parameter set

verbose=0;

% Unpack matfileObj
varlist = who(matfileObj);
reqVars = {'angles','experimental_modelA','metadata_T_all','RF_all'};
assert(all(ismember(reqVars, varlist)))

experimental_modelA = matfileObj.experimental_modelA;
metadata_T = matfileObj.metadata_T_all;

% RF_all = matfileObj.RF_all; % iomechlab cluster: uploads whole variable to RAM, but does not broadcast in parfor loop.
[Nz,Nx,NT,N_mu,N_psi,Nl] = size(matfileObj,'RF_all');

% Combine submodels
estimation_model = model_SuperModel({iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl});

% create data_in
data_in = experimental_modelA.data_out;
data_in.verbose = verbose;

% Solve estimation problem for RF
i=10; % 9
j=1;
RF = zeros(Nz,Nx,NT);
for l=lvec
    RF = RF + squeeze(matfileObj.RF_all(:,:,:,i,j,l));
end
data_in.RF = RF;
estimation_model = estimation_model.solve(data_in);
assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
N_f = length(estimation_model.data_out.c_dispersion);
c_hat = estimation_model.data_out.c_dispersion;

f_ls = estimation_model.data_out.f_ls;
f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);
f_ls = f_ls(f_ls_idx);

% % Calculate theoretical dispersion curve
% f_ls = estimation_model.data_out.f_ls;
% f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);
% f_ls = f_ls(f_ls_idx);
% w_ls = 2*pi*f_ls'; % column vector
% w_ls_sqd = w_ls.^2;
% mu1 = 1000*(metadata_T.elasVal)'; % row vector (CONVERT kPa-->Pa)
% mu2 = (metadata_T.viscVal)'; % row vector
% mu1_sqd = mu1.^2;
% mu2_sqd = mu2.^2;
% rho = 1000; % kg/m^3
% c_p = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity

% Calculate theoretical dispersion curve
dataset_all = matfileObj.dataset_all; 
mechanics_mdl = experimental_modelA.submodels{1};
atcr_mdl = estimation_model.submodels{2};
xs = estimation_model.data_out.xs;
zs = atcr_mdl.data_out.zs;
ts = atcr_mdl.data_out.ts;
fft_mdl = estimation_model.submodels{3};
dispersion_mdl = estimation_model.submodels{4};

% get velocities
data_in2 = struct();
data_in2.V = dataset_all(:,:,i);
data_in2.verbose = 0;
mechanics_mdl2 = mechanics_mdl;
mechanics_mdl2 = mechanics_mdl2.solve(data_in2);

% Calculate theoretical dispersion curve
supermodel = model_SuperModel([estimation_model.submodels,experimental_modelA.submodels]);
c_p = getTheoreticalDispersion(supermodel,dataset_all(:,:,i));
c_p = c_p(f_ls_idx);

% Filter c_hat to f_range
c_hat = c_hat(f_ls_idx);

%% Calculate error
% vm = atcr_mdl.data_out.vm;
% vm_t = mechanics_mdl.get_velocities(experiment_mdl.data_out.xs,atcr_mdl.data_out.zs,atcr_mdl.data_out.ts,1);
% rel_err_vm = norm(vm_t+vm,"fro")/norm(vm_t,"fro"); % relative squared error?

%% Visualize displacements
% delay = 0.05; % seconds
% figure(1)
% dsp_obj = mechanics_mdl.data_out.dsp_fcn;
% dsp_obj.visualize_time(imgen_mdl.data_out.positions,imgen_mdl.ts,delay)

%% Visualize theoretical velocities
% figure(2)
% dsp_obj = mechanics_mdl.data_out.dsp_fcn;
% dsp_obj.visualize_spacetime(imgen_mdl.data_out.xs,atcr_mdl.data_out.ts)

%% Visualize images
% figure(3)
% DR = 60; % dynamic range (dB)
% log_scale_bool = 0;
% iqdemod_mdl.visualize_images(imgen_mdl.data_out.xs,imgen_mdl.ts,delay,log_scale_bool)

%% View Received Signals between time steps
% figure(4)
% shift = 0;
% iqdemod_mdl.visualize_signals_btwn_timesteps(shift);

%% Visualize velocities
% figure(5)
% delay=0.05;
% atcr_mdl.visualize_velocities(iqdemod_mdl.data_out.zs, ...
%     imgen_mdl.data_out.xs,imgen_mdl.ts,delay)
% title("Observed Particle Velocities (final timestep)")

%% Visualize spacetime velocities
figure(6)
fft_mdl.visualize_spacetime();
title("Observed Particle Velocities")

%% Visualize kspace velocities
figure(7)
fft_mdl.visualize_kspace();

figure(9)
fft_mdl.visualize_kspace(1);

%% Visualize dispersion curve
figure(8)
dispersion_mdl.visualize_dispersion_curve(1);
hold on

% plot theoretical dispersion curve
plot(f_ls,c_p)
title("Dispersion Curve")
% plot([-100 -100],[0 30],'--r')
% plot([-600 -600],[0 30],'--r')
ylim([0 30])
xlim([100 600])
legend('estimated','theoretical')
hold off

