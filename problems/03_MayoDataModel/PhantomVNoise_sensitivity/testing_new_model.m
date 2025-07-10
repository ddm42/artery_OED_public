% Daniel Michael - ddm42
%
% Purpose: to begin the Toy Problem
clc; clear;

%% Variables
problem_filename = "MayoDataOED";
N_scat = 100;
k_downsample_desired = 3;
seed = 43;
% rng(43);
save_bool = false;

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
data_filename_Mayo = "Dataset_5pos_both_small.mat";
load(strcat(data_folder_Mayo,data_filename_Mayo))

% Postprocess Mayo Dataset
MC_struct = load(fullfile(data_folder_Mayo,data_filename_Mayo));

% Postprocess Mayo Dataset
[metadata_T,dataset] = MayoData_postprocessing(MC_struct.dataset,MC_struct.profiles,MC_struct.elasVal,MC_struct.viscVal);
clear MC_struct

%% make directory
figure_folder = fullfile(data_folder,problem_filename,"Figures","PhantomVNoise_testing");
[status,msg,msgID] = mkdir(figure_folder);
if ~status
    fprintf("%s\n",msg)
    fprintf(msgID)
end

%% Mechanics model
xs_Mayo = linspace(-.01,.01,size(dataset,1));
fs_t_Mayo = 16e3;
dt_Mayo = 1/fs_t_Mayo;
ts_Mayo = 0:dt_Mayo:dt_Mayo*(size(dataset,2)-1);
SNRdB = -18; % -23dB=bad -18dB=medium -15dB=good -12dB=low noise -10dB=no noise
mechanics_mdl = model_MayoDataWNoise(xs_Mayo,ts_Mayo,SNRdB);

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
N_angles_temp = 3; 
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
f_t = fprf/N_angles_temp; % blurring is now being simulated. No need for fake slow-time frequency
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

%% SuperModel
% scale dataset (particle velocities)
atcr_range_upper_bound = c*f_t/fdemod/8;
velocity_upper_bound = .015; % m/s
dataset = dataset./max(dataset,[],[1 2])*velocity_upper_bound;

% filter rows
Rthr = 0.15; % [ratio]
r_0 = 1; % [cm]
f_0 = 400; % [Hz]
[~,mask_temp] = filterMetadataByAmpRatio(metadata_T.elasVal,metadata_T.viscVal,f_0,r_0,Rthr);
fnum=2;
vertPos=3;
nslvl=1;
row_ids = find(all([mask_temp,metadata_T.fnum==fnum,metadata_T.vertPos==vertPos,metadata_T.nslvl==nslvl],2));

% choose Mayo sample
sample_no = row_ids(2);

% pack models and solve
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
experiment_mdl = model_SuperModel(submodels);

%% Solve
data_in.V = dataset(:,:,sample_no); 
data_in.verbose = verbose;
experiment_mdl = experiment_mdl.solve(data_in);

% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};
iqdemod_mdl = submodels{3};
atcr_mdl = submodels{4};
fft_mdl = submodels{5};
dispersion_mdl = submodels{6};

k_downsample = iqdemod_mdl.data_out.k_downsample;
%% getting info
data_out = experiment_mdl.data_out;
xs = data_out.xs;
zs = data_out.zs;
dx = xs(2)-xs(1);
dz = zs(2)-zs(1);

%% Calculate error
vm = atcr_mdl.data_out.vm;
vm_t = mechanics_mdl.get_velocities(experiment_mdl.data_out.xs,atcr_mdl.data_out.zs,atcr_mdl.data_out.ts,1);
rel_err_vm = norm(vm_t+vm,"fro")/norm(vm_t,"fro"); % relative squared error?

%% Visualize displacements
delay = 0.01; % seconds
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

%% RF Plots (fast-slow time)
RF_saved = data_out.RF;
RF = squeeze(RF_saved(:,26,:)); % first time step
imgen_mdl = experiment_mdl.getSubmodel("model_ImageGeneration");
ts = imgen_mdl.data_out.ts;
zs = imgen_mdl.data_out.zs;
fs_t = 1/(ts(2)-ts(1)); % 1/m
fs_z = 1/(zs(2)-zs(1)); % 1/m

[M,N] = size(RF);
padfactor = 10;

[RF_spec,ft,fz] = easyFFT2(RF,fs_t,fs_z,M*padfactor,N*padfactor);

figure(16)
imagesc(ts,zs,RF)
title("RF")
xlabel("slow-time (s)")
ylabel("depth (m)")
figure(17)
imagesc(ft,fz,abs(RF_spec))
title("RF Spectrum")
xlabel("Doppler Frequency [Hz]")
ylabel("wavenumber [cycles/m]")
set(gca, 'YDir', 'normal');

%% View Received Signals between time steps
% figure(4)
% shift = 0;
% iqdemod_mdl.visualize_signals_btwn_timesteps(shift);

%% Visualize velocities
% figure(5)
% delay=0.01;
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

%% Visualize dispersion curve
figure(8)
dispersion_mdl.visualize_dispersion_curve();
hold on

% calculate theoretical dispersion curve
f_ls = fft_mdl.data_out.f_ls;
w_ls = 2*pi*(f_ls)'; % column vector
w_ls_sqd = w_ls.^2;
mu1 = 1000*(metadata_T.elasVal(sample_no))'; % row vector (CONVERT kPa-->Pa)
mu2 = (metadata_T.viscVal(sample_no))'; % row vector
mu1_sqd = mu1.^2;
mu2_sqd = mu2.^2;
rho = 1000; % kg/m^3
c_p2 = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity

% % calculate theoretical dispersion curve (ALT.)
% c_p = getTheoreticalDispersion(experiment_mdl,dataset(:,:,sample_no));

% plot theoretical dispersion curve
% plot(f_ls,c_p)
plot(f_ls,c_p2)
plot([100 100],[0 30],'--r')
plot([600 600],[0 30],'--r')
ylim([0 10])
xlim([100 600])
legend('withUSnoise','KVanalytical','Location','southeast')
hold off

fnum = metadata_T.fnum(sample_no);
vertPos = metadata_T.vertPos(sample_no);
nslvl =  metadata_T.nslvl(sample_no);
title(sprintf("SNR=%.0fdB; mu1=%.0fkPa; mu2=%.1fPa-s; F/N=%.0f; vertPos=%.0f; nslvl=%.0f",SNRdB,mu1/1000,mu2,fnum,vertPos,nslvl));

if save_bool
    print(gcf, fullfile(figure_folder,sprintf('DispCurve_%.0fSNRdB_%.0fkPa_%.1fPas.png',SNRdB,mu1/1000,mu2)), '-dpng', '-r300')
end



%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end
