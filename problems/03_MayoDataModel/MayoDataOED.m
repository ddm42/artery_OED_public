% Daniel Michael - ddm42
%
% Purpose: to begin the Toy Problem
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

%% Import Mayo Data
data_folder_Mayo = fullfile(data_folder,"ML_Data_2025","a");
data_folder_Mayo = string(data_folder_Mayo{1}(1:end-1));
data_filename_Mayo = "Dataset_5pos_both_small.mat";
load(strcat(data_folder_Mayo,data_filename_Mayo))

% Postprocess Mayo Dataset
[metadata_T_all,dataset] = MayoData_postprocessing(dataset,profiles,elasVal,viscVal);
clear elasVal viscVal profiles groups

%% Mechanics model
xs_Mayo = linspace(-.01,.01,size(dataset,1));
fs_t_Mayo = 16e3;
dt_Mayo = 1/fs_t_Mayo;
ts_Mayo = 0:dt_Mayo:dt_Mayo*(size(dataset,2)-1);
mechanics_mdl = model_MayoData(xs_Mayo,ts_Mayo);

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
roi_dims = [xs_Mayo(1),xs_Mayo(end);receive_aperture.yc_min,receive_aperture.yc_max;.025,.02575]; % m
% N_scat = 50;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Image Generation model
% % define angles
N_angles_temp = 1; 
theta_min_temp=-15*pi/180;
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
fprf = 16000; % [Hz] pulse repetition frequency
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2,fprf);

% define frame rate (slow-time)
% f_t = 1000; % [Hz] : good estimate for frame rate f_t=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
N_angles_theoretical = 4;
f_t = fprf/N_angles_theoretical; % slow-time frequency if there were 4 plane wave angles
T_t = 1/f_t; % seconds

% define time vector
f_ls_min_desired = 100; %Hz
Totaltimeneeded = 1/f_ls_min_desired; % s
n_slowTimeSteps = (Totaltimeneeded/T_t)+1; % max(ts_Mayo)=.0187 seconds 
time = [0,T_t*n_slowTimeSteps,T_t]; % time=[t_i,t_f,dt]
ts = time(1):time(3):time(2);

% create Field II model
verbose=1;
imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,ts,verbose);

%% IQ demodulation
fdemod = f0; % fdemod
iqdemod_mdl = model_IQdemod(fdemod);
iqdemod_mdl.filt_order = 6;

%% Autocorrelation
Twin = 2;
Zwin = 6; % make sure this is > max_displacement_pixels
MedFiltFlag = 0;
TemporalFilter = 0;
SpatialMedianFilter = 0;
atcr_mdl = model_Autocorrelation(c,f_t,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);

%% FFT Model
z_min_fft = .0251;
z_max_fft = .0256;
x_padding_factor = 5; % zero padding factor used to increase spectrum resolution
t_padding_factor = 20; % zero padding factor used to increase spectrum resolution
fft_mdl = model_FFT(z_min_fft,z_max_fft,x_padding_factor,t_padding_factor);

%% Dispersion Model
p_dispersion = 4;
dispersion_mdl = model_DispersionCurve(p_dispersion);

%% SuperModel
% scale dataset (particle velocities)
atcr_range_upper_bound = c*f_t/fdemod/8;
velocity_upper_bound = .015; % m/s
dataset = dataset./max(dataset,[],[1 2])*velocity_upper_bound;

% pack models and solve
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.V = dataset(:,:,1); 
data_in.verbose = verbose;
experiment_mdl = experiment_mdl.solve(data_in);

% unpack models
data_out = experiment_mdl.data_out;
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};
fft_mdl = submodels{5};
dispersion_mdl = submodels{6};

k_downsample = iqdemod_mdl.data_out.k_downsample;

%% Solve OED Problem
% define seeds_ROI
N_psi = 3;
seeds_ROI = 1:N_psi;

% randomly choose prior samples (c,V)
N_c = 10; % size of reduced dataset
rng('default');
rng(seed);
index_ls = datasample(1:size(dataset,3),N_c,'Replace',false);
metadata_T = metadata_T_all(index_ls,:);
V = dataset(:,:,index_ls);
w_ls = 2*pi*(100:100:500)'; % column vector
w_ls_sqd = w_ls.^2;
mu1 = 1000*(metadata_T.elasVal)'; % row vector (CONVERT kPa-->Pa)
mu2 = (metadata_T.viscVal)'; % row vector
mu1_sqd = mu1.^2;
mu2_sqd = mu2.^2;
rho = 1000; % kg/m^3
c_p = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity

% define angles 
N_theta = 7; % number of angles
theta_min=-15*pi/180;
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

% solve OED problem
[optimal_params, opt_crt_vec, c_hat, f, map_LtoK, k_min] = solveOEDMayoData_Global(seeds_ROI,c_p,V,angles,...
    OptCrtHdl,mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl);

% Saving Workspace
%%
if save_bool
    dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    var_filename = sprintf('%s_ijk_%.0f_%.0f_%.0f_%s.mat',problem_filename,N_c,N_psi,N_Xi,dateTimeString);
    save(fullfile(data_folder,problem_filename,var_filename))
end

%% Load Data
clearvars -except data_folder problem_filename
load(fullfile(data_folder,problem_filename,"MayoDataOED_ijk_10_15_21_20250304_102505.mat"))

%% Switch Optimization Criterion
optcrtcase = 1;
switch optcrtcase
    case 1 % EBR
        OptCrtHdl = @OptCrtEBR;
        OptCrtStr = "EBR";
        OptCrtClrbrLbl = "Empirical Bayes' Risk";
        opt_crt_vec = OptCrtEBR(c_hat,c_p);
        
    case 2 % Variance
        OptCrtHdl = @OptCrtVariance;
        OptCrtStr = "Var";
        OptCrtClrbrLbl = "Variance";
        opt_crt_vec = OptCrtVariance(c_hat,c_p);
end
[~,k_min] = min(opt_crt_vec);

%% Define Expert Choice (EC) angles
EC1 = 5; % experts use -4, 0, 4°
EC2 = 0; % experts use -4, 0, 4°

l1 = find(angles==pi/180*EC1);
l2 = find(angles==pi/180*EC2);
l1l2 = [l1,l2];
k_EC = find(prod(map_LtoK == [l1,l2],2) | prod(map_LtoK == [l2,l1],2));

%% Plot Optimality Criterion
figure(11)
opt_crt_max = max(opt_crt_vec);
opt_crt_min = min(opt_crt_vec);
opt_crt_range = opt_crt_max-opt_crt_min;
opt_crt_img = (opt_crt_min-opt_crt_range/50)*ones(N_theta);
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
E = c_hat-c_p; % error
SE = E.^2; % squared error
SSE_ijk = squeeze(sum(SE,1)); % sum of squared error
SSE_pk = reshape(SSE_ijk,[],N_Xi);
groupings = 2*ones(N_Xi,1);
groupings(k_min) = 0;
groupings(k_EC) = 1;
boxplot(SSE_pk,groupings,Labels=[strcat("\xi*:",OptCrtStr),sprintf("\\xi_{EC}:{%d,%d}°",EC1,EC2),"\xi_{other}"])
set(gca, 'TickLabelInterpreter', 'tex','FontSize',14);
ylabel('Error: $\|\hat{c} - c\|^2_2$',"Interpreter","latex","FontSize",20)
title("Optimal Experimental Parameters vs. The Rest")

%% Plot Optimal vs. Rest (relative error)
% figure(14)
% % calculate error
% E = c_hat-c; % error
% rel_err_ijk = squeeze(vecnorm(E)./vecnorm(c));
% rel_err_pk = reshape(rel_err_ijk,[],N_Xi);
% groupings = ones(N_Xi,1);
% groupings(k_min) = 0;
% boxplot(SSE_pk,groupings,Labels=[strcat("\xi*:",OptCrtStr),"\xi_{other}"])
% set(gca, 'TickLabelInterpreter', 'tex','FontSize',14);
% ylabel('Rel. Error: $\|\hat{c} - c\|_2 / \|c\|_2 $',"Interpreter","latex","FontSize",20)
% title("Optimal Experimental Parameters vs. The Rest")

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end
