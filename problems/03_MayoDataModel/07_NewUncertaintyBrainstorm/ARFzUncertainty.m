% Daniel Michael - ddm42
%
% Purpose: to study change in dispersion curve due to viscosity uncertainty
%   phase velocity computed using phantom velocities
clc; clear;

%% Variables
problem_filename = "MayoDataOED";
save_bool = true;
N_scat = 5;
k_downsample_desired = 3;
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

%% Import Mayo Data
data_folder_Mayo = fullfile(data_folder,"ML_Data_2025","a");
data_folder_Mayo = string(data_folder_Mayo{1}(1:end-1));
data_filename_Mayo = "Dataset_5pos_both_controls_allPos.mat";
MC_struct = load(fullfile(data_folder_Mayo,data_filename_Mayo));

% Postprocess Mayo Dataset
[metadata_T,dataset] = MayoData_postprocessing(MC_struct.dataset,MC_struct.profiles,MC_struct.elasVal,MC_struct.viscVal,1);
clear MC_struct

%% make directory
figure_folder = fullfile(data_folder,problem_filename,"Figures","ARFzUncertainty");
[status,msg,msgID] = mkdir(figure_folder);
if ~status
    fprintf("%s\n",msg)
    fprintf(msgID)
end

%% Mechanics model
xs_Mayo = linspace(0,.02,size(dataset,1));
zs_Mayo = [-.009,-.0045,0,.0045,.009];
fs_t_Mayo = 16e3;
dt_Mayo = 1/fs_t_Mayo;
ts_Mayo = 0:dt_Mayo:dt_Mayo*(size(dataset,2)-1);
ARFx_mech = -.01;
ARFz_mech = 0;
mechanics_mdl = model_MayoData_fullwave_5pos(xs_Mayo,ts_Mayo,zs_Mayo,ARFx_mech,ARFz_mech);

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
roi_dims = [-.01,.01;receive_aperture.yc_min,receive_aperture.yc_max;.025,.02575]; % m
% N_scat = 50;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);

%% Image Generation model
% % define angles
N_angles_temp = 1; 
theta_min_temp=-4*pi/180;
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
N_angles_prf = N_angles_temp;
f_t = fprf/N_angles_prf; % blurring is now being simulated. No need for fake slow-time frequency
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
atcr_mdl = model_Autocorrelation(c,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);

%% FFT Model
z_min_fft = .0251;
z_max_fft = .0256;
x_padding_factor = 100; % zero padding factor used to increase spectrum resolution
t_padding_factor = 20; % zero padding factor used to increase spectrum resolution
fft_mdl = model_FFT(z_min_fft,z_max_fft,x_padding_factor,t_padding_factor);

%% Dispersion Model
dispersion_mdl = model_DispersionCurve();

%% Dataset Prep
% scale dataset (particle velocities)
fdemod = f0;
velocity_upper_bound = .015; % m/s
dataset = dataset./max(dataset,[],[1 2])*velocity_upper_bound;

% % filterMetadataByAmpRatio
% Rthr = 0.15; % [ratio]
% r_0 = 1; % [cm]
% f_0 = 400; % [Hz]
% [valid_rows,~] = filterMetadataByAmpRatio(metadata_T.elasVal,metadata_T.viscVal,f_0,r_0,Rthr);
% metadata_T = metadata_T(valid_rows,:);
% dataset = dataset(:,:,valid_rows);

%% SuperModel
% choose Mayo sample
sample_no = 66;

% pack models and solve
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);
data_in.V = squeeze(dataset(:,:,sample_no,:)); 
data_in.verbose = verbose;
experiment_mdl = experiment_mdl.solve(data_in);

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end

%% compute all theoretical phase velocities
% mu1 = (1:1:25)'; % kPa
mu1 = [15,20,25];
% mu2 = (0:0.5:10); % Pa-s
mu2 = [2,4];
ARFz = linspace(-.009,.009,8); % bounds = [-.9,.9] cm
% ARFz = ARFz/100; % Convert cm --> m
P = length(mu1);
Q = length(mu2);
R = length(ARFz);
c_p = zeros(1,P,Q,R);

f_range = [100,600];
progressbar(0)
for p = 1:P
    for q = 1:Q
        % find V
        mu1_p = mu1(p);
        mu2_q = mu2(q);
        mask_pq = all([metadata_T.elasVal==mu1_p,metadata_T.viscVal==mu2_q],2);
        for r = 1:R
            % shift ARFz
            ARFz_r = ARFz(r);
            experiment_mdl.submodels{1}.ARFz = ARFz_r;

            % compute c_p
            [c_p_temp,vm_t,f_ls,experiment_mdl2] = getTheoreticalDispersion(experiment_mdl,squeeze(dataset(:,:,mask_pq,:)),f_range);
            c_p(1:length(c_p_temp),p,q,r) = c_p_temp;
            progressbar(((p-1)*Q*R+(q-1)*R+r)/(P*Q*R))
        end
    end
end

%% Grid of plots

MU1v = mu1;
MU2v = mu2;

figure(1)
tiledlayout(P,Q);  % Define rows x columns based on length(MU1v)
font_size = 16;
for p = 1:length(MU1v)
    for q = 1:length(MU2v)
        nexttile;
        MU1 = MU1v(p);          
        MU2 = MU2v(q); 
        cp_slice = squeeze(c_p(:, p, q, :));
        for k = 1:length(ARFz)
            plot(f_ls, cp_slice(:, k), 'DisplayName', ['ARFz=' num2str(ARFz(k)*100,3)]);
            hold on;
        end
        hold off;
        xlim([100,700])
        xlabel('Frequency (Hz)','FontSize',font_size);
        ylabel('c_p (m/s)','FontSize',font_size);
        title(['\mu_1 = ' num2str(MU1) ' kPa; \mu_2 = ' num2str(MU2) 'Pa-s'],'FontSize',font_size+2);
        legend();
    end
end
sgtitle("ARFz Sensitivity",'FontSize',font_size+2)
if save_bool
    print(gcf, fullfile(figure_folder,'MU1MU2_grid.png'), '-dpng', '-r300')
end















