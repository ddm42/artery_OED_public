% Daniel Michael - ddm42
%
% Purpose: to begin the Toy Problem
clc; clear;

%% Variables
save_bool = true;
problem_filename = "ElasticBar_2D_ConvergenceStudy";
N_scat = 750;
k_downsample_desired = 3;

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
N_mu = 5; % 30/2
E_min = 2.8; % modulus of elasticity; E=2.8,Z0=.028-->v=Z0/E=.01 m/s
E_max = 3.6;
prior_samples = rand(1,N_mu)*(E_max-E_min)+E_min;

% define angles 
N_theta = 41; % number of angles
theta_min=-20*pi/180;
theta_max=-theta_min;
angles = linspace(theta_min,theta_max,N_theta);
N_Xi = nchoosek(N_theta,2);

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
[optimal_params, opt_crt_vec, m_hat, map_LtoK, k_min] = solveToyProblem(seeds_ROI,prior_samples,angles,...
    OptCrtHdl,@ErrNormFrobSquared,@RegNone,dsp_fcn,mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,m0);

%% Saving Workspace
if save_bool
    dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    var_filename = sprintf('%s_ijk_%.0f_%.0f_%.0f_%s.mat',problem_filename,N_mu,N_psi,N_Xi,dateTimeString);
    save(strcat(data_folder,var_filename))
end

%% Load Data
% clearvars -except data_folder
% load(strcat(data_folder,"ElasticBar_2D_ConvergenceStudy_ijk_30_50_820_20250203_083436.mat"))

%% Switch Optimization Criterion
% optcrtcase = 1;
% switch optcrtcase
%     case 1 % EBR
%         OptCrtHdl = @OptCrtEBR;
%         OptCrtStr = "EBR";
%         OptCrtClrbrLbl = "Empirical Bayes' Risk";
%         opt_crt_vec = OptCrtEBR(m_hat,prior_samples);
%         
%     case 2 % Variance
%         OptCrtHdl = @OptCrtVariance;
%         OptCrtStr = "Var";
%         OptCrtClrbrLbl = "Variance";
%         opt_crt_vec = OptCrtVariance(m_hat,prior_samples);
% end
% [~,k_min] = min(opt_crt_vec);

%% Plot Optimality Criterion
figure(11)
opt_crt_img = zeros(N_theta);
for k = 1:N_Xi
    l1 = map_LtoK(k,1);
    l2 = map_LtoK(k,2);
    opt_crt_img(l2,l1)=opt_crt_vec(k);
end
l1 = map_LtoK(k_min,1);
l2 = map_LtoK(k_min,2);
anglesDeg = angles*180/pi;
imagesc(anglesDeg,anglesDeg,opt_crt_img)
title(sprintf("Optimality Criterion: minimum at (%.2f,%.2f) degrees",anglesDeg(l1),anglesDeg(l2)))
cmap = parula(256);
cmap(1,:) = 0;
colormap(cmap)
clrbr = colorbar;
clrbr.Label.String = OptCrtClrbrLbl;
d_theta = anglesDeg(2)-anglesDeg(1);
rectangle('Position',[anglesDeg(l1)-.5*d_theta,anglesDeg(l2)-.5*d_theta,d_theta,d_theta],'EdgeColor','r')
xticks(anglesDeg)
yticks(anglesDeg)
xtickformat('%.1f')
ytickformat('%.1f')
xlabel('\theta_1 (degrees)')
ylabel('\theta_2 (degrees)')

%% Plot Optimality Criterion (Contour Plot)
figure(12)
opt_crt_img = zeros(N_theta);
for k = 1:N_Xi
    l1 = map_LtoK(k,1);
    l2 = map_LtoK(k,2);
    opt_crt_img(l2,l1)=opt_crt_vec(k);
end
l1 = map_LtoK(k_min,1);
l2 = map_LtoK(k_min,2);
anglesDeg = angles*180/pi;
contourf(anglesDeg,anglesDeg,opt_crt_img)
title(sprintf("Optimality Criterion: minimum at (%.2f,%.2f) degrees",anglesDeg(l1),anglesDeg(l2)))
clrbr = colorbar;
clrbr.Label.String = OptCrtClrbrLbl;
hold on 
scatter(anglesDeg(l1),anglesDeg(l2),'r','filled')
xticks(anglesDeg)
yticks(anglesDeg)
xtickformat('%.1f')
ytickformat('%.1f')
xlabel('\theta_1 (degrees)')
ylabel('\theta_2 (degrees)')

%% Plot Optimal vs. Rest
figure(13)
% calculate error
prior_samples = reshape(prior_samples,[],1);
err_ijk = abs(m_hat-prior_samples);
err_pk = reshape(err_ijk,[],N_Xi);
groupings = ones(N_Xi,1);
groupings(k_min) = 0;
boxplot(err_pk,groupings,Labels=[strcat("\xi*:",OptCrtStr),"\xi_{other}"])
set(gca, 'TickLabelInterpreter', 'tex','FontSize',14);
ylabel('Error: $\|\hat{m} - \mu\|_2$',"Interpreter","latex","FontSize",20)
title("Optimal Experimental Parameters vs. The Rest")

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end
