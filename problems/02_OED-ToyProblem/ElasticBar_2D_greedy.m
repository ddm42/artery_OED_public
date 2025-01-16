% Daniel Michael - ddm42
%
% Purpose: to begin the Toy Problem
clc; clear;

%% Variables
save_bool = false;
problem_filename = "ElasticBar_2D";
N_scat = 750;
k_downsample_desired = 3;

%% Add Path
% addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
% addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
% data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";
addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
addpath("/Users/ddm42/gitRepos/FieldII/m_files/")
data_folder = '/Users/ddm42/Library/CloudStorage/GoogleDrive-defensedaniel@gmail.com/My Drive/1_Work-Duke-Research/Artery_Research/data/artery_OED/';

%% Start Field II
field_init
seed = 43;

%% Define System Variables
% Set field properties
fs_F2 = 100e6; % Sampling frequency [Hz]
c = 1540; % Speed of sound [m/s]
set_field('fs',fs_F2) 
set_field('c',c) 

%% Define Transducers
% Transducer properties
param = getparam('L12-3v');
kerf = param.kerf; % meters
% z_focus = param.focus; % meters
focus=[0 0 1000]; % Initial focal point [m] <--------- What is the maximum depth for xdc_linear_array?
% N_elements = param.Nelements; %<------------------------------------CHANGE?
N_elements = 41;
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
roi_dims = [-.0015,.0015;receive_aperture.yc_min,receive_aperture.yc_max;.025,.028]; % m
% N_scat = 50;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Image Generation model
% % define angles
N_angles_temp = 2; 
theta_min_temp=-20*pi/180;
theta_max_temp=-theta_min_temp;
angles = linspace(theta_min_temp,theta_max_temp,N_angles_temp);

% define zs
% k_downsample_desired = 2; % check if this was the final k_downsample
k_downsample_precalculated = max(1,floor(fs_F2/2/f0));
dz_precalculated = (c/2/fs_F2)*k_downsample_precalculated;
dz_desired = dz_precalculated/k_downsample_desired;
zs = roi_dims(3,1):dz_desired:roi_dims(3,2);

% define xs
% xs = linspace(receive_aperture.xc_min,receive_aperture.xc_max,receive_aperture.no_ele);
% xs = 0;
xs = linspace(receive_aperture.xc_min,receive_aperture.xc_max,receive_aperture.no_ele);
xs = xs(xs>=roi_dims(1,1) & xs<=roi_dims(1,2));
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2);

% define frame rate (slow-time)
fprf = 1000; % [Hz] : good estimate for frame rate fprf=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
Tprf = 1/fprf; % seconds

% define time vector
n_slowTimeSteps = 1; 
time = [0,Tprf*n_slowTimeSteps,Tprf]; % time=[t_i,t_f,dt]
times = time(1):time(3):time(2);

% create Field II model
verbose=0;
imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,times,verbose);

%% Mechanics model
mechanics_mdl = model_dsp();
E_temp = .03;
dsp_fcn = dsp_ElasticBar(E_temp);

%% IQ demodulation
fdemod = f0; % fdemod
iqdemod_mdl = model_IQdemod(fdemod);

%% Autocorrelation
Twin = 1;
Zwin = 12; % make sure this is > max_displacement_pixels
MedFiltFlag = 0;
TemporalFilter = 0;
SpatialMedianFilter = 0;
atcr_mdl = model_Autocorrelation(c,fprf,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);

%% SuperModel
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl};%,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.dsp_fcn = dsp_fcn; 
data_in.verbose = verbose;
experiment_mdl = experiment_mdl.solve(data_in);

% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};

k_downsample = iqdemod_mdl.data_out.k_downsample;

%% Solve OED Problem
% add gridpoints from experimental data to theoretical_model
[mechanics_mdl.X,mechanics_mdl.Z] = meshgrid(experiment_mdl.data_out.xs,experiment_mdl.data_out.zs);
mechanics_mdl.ts = times(1:end-1);

% define seeds_ROI
N_psi = 3;
seeds_ROI = 1:N_psi;

% define prior samples (E)
N_mu = 3;
E_min = 2.8; % modulus of elasticity; E=2.8,Z0=.028-->v=Z0/E=.01 m/s
E_max = 3.6;
prior_samples = rand(1,N_mu)*(E_max-E_min)+E_min;

% define angles 
N_theta = 3; % number of angles
theta_min=-20*pi/180;
theta_max=-theta_min;
angles = linspace(theta_min,theta_max,N_theta);
N_a = 3;

% choose Optimality Criterion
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
end

% define initial guess for estimation problem
m0 = .01;

% solve OED problem
[optimal_angles, phi_hist] = solveToyProblemGreedy(seeds_ROI,prior_samples,angles,N_a,...
    OptCrtHdl,@ErrNormFrobSquared,@RegNone,dsp_fcn,mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,m0);

% Saving Workspace
%%
if save_bool
    dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    var_filename = sprintf('%s_ijk_greedy_%s_%.0f_%.0f_%.0f_%s',problem_filename,OptCrtStr,N_mu,N_psi,N_theta,dateTimeString);
    save(strcat(data_folder,var_filename))
end

%% Load Data
% clearvars -except data_folder
% load(strcat(data_folder,"ElasticBar_2D_ijk_greedy_EBR_10_15_41_20250130_111041.mat"))

%% Table Angle Order
if save_bool
    opt_angles_degs = optimal_angles*180/pi;
    angleOrder = (1:N_a)';
    optimal_params_table = table(angleOrder,opt_angles_degs);
    writetable(optimal_params_table,strcat(data_folder,var_filename),"FileType","spreadsheet")
end

%% Angle (Degrees) vs N_a
opt_angles_degs = optimal_angles*180/pi;
figure(11)
stem(opt_angles_degs,'LineWidth',1.5)
xlabel("Angle Order (chosen in greedy)",FontSize=14)
ylabel("Angle (degrees)",FontSize=14)
title("PWC angles chosen in order by greeedy algorithm",FontSize=16)

%% Plot Optimality Criterion vs. N_a
figure(12)
plot(1:N_a,phi_hist,LineWidth=1.5)
ylabel(sprintf("Optimality Criterion (%s)",OptCrtStr),"FontSize",14)
xlabel("number of PWC angles chosen","FontSize",14)
title(sprintf("Optimality Criterion (%s) vs. N_a (Greedy)",OptCrtStr),FontSize=16)

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end
