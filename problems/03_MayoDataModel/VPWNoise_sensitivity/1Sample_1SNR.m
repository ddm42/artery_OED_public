% Daniel Michael - ddm42
%
% Purpose: to begin the Toy Problem
clc; clear;

%% Variables
problem_filename = "MayoDataOED";
N_scat = 200;
k_downsample_desired = 3;
seed = 43;
rng(seed);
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
% figure_folder = fullfile(data_folder,problem_filename,"Figures","PhantomVNoise_sensitivity");
% [status,msg,msgID] = mkdir(figure_folder);
% if ~status
%     fprintf("%s\n",msg)
%     fprintf(msgID)
% end

%% Mechanics model
xs_Mayo = linspace(-.01,.01,size(dataset,1));
fs_t_Mayo = 16e3;
dt_Mayo = 1/fs_t_Mayo;
ts_Mayo = 0:dt_Mayo:dt_Mayo*(size(dataset,2)-1);
SNRdB = 5;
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
c_hat_angles = 180/pi*angles;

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
N_angles_prf = 4;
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
atcr_range_upper_bound = c*f_t/fdemod/8;
velocity_upper_bound = .015; % m/s
dataset = dataset./max(dataset,[],[1 2])*velocity_upper_bound;

% filterMetadataByAmpRatio
Rthr = 0.15; % [ratio]
r_0 = 1; % [cm]
f_0 = 400; % [Hz]
[~,mask_temp] = filterMetadataByAmpRatio(metadata_T.elasVal,metadata_T.viscVal,f_0,r_0,Rthr);
fnum=2;
vertPos=3;
nslvl=1;
valid_rows = find(all([mask_temp,metadata_T.fnum==fnum,metadata_T.vertPos==vertPos,metadata_T.nslvl==nslvl],2));

%% Solve ONCE
verbose=0;

% Combine submodels
submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl};
estimation_model = model_SuperModel(submodels);

% create data_in
data_in.V = dataset(:,:,valid_rows(1)); 
data_in.verbose = verbose;

% solve one time
estimation_model = estimation_model.solve(data_in);

fft_mdl = estimation_model.getSubmodel("model_FFT");
[Nk_up,Nf_up] = size(fft_mdl.data_out.vm_kspace_up);

[Nxv,Nzv] = size(fft_mdl.data_out.vm_spacetime);

%% solve and plot
% define figure folder
figure_folder = fullfile(data_folder,problem_filename,"Figures","PhantomVNoise_sensitivity");

% choose noise levels
SNRdBs = [-10,-15,-20,-25];
N_SNRdBs = length(SNRdBs);

% initialize variables
Is = valid_rows([1,2,3,4]);
N_nssamples = 5; % number of white noise samples used
Np = length(Is);
f_ls = estimation_model.data_out.f_ls;
N_f = length(estimation_model.data_out.c_dispersion);

c_hat = zeros(N_f,N_nssamples,N_SNRdBs,Np);
c_hat_mask = zeros(N_f,N_nssamples,N_SNRdBs,Np,'logical');
c_p2 = zeros(N_f,Np);
Vspectrum = zeros(Nk_up,Nf_up,N_SNRdBs,Np);
Vspacetime = zeros(Nxv,Nzv,N_SNRdBs,Np);

% solve loop
logFile = 'progress_log_PhantomVNoise.txt'; % Define log file
pid = feature('getpid');
for p = 1:Np
    i = Is(p);
    data_in.V = dataset(:,:,i);
    
    % %% Analytical Dispersion Curve
    % calculate theoretical dispersion curve
    w_ls = 2*pi*(f_ls)'; % column vector
    w_ls_sqd = w_ls.^2;
    mu1 = 1000*(metadata_T.elasVal(i))'; % row vector (CONVERT kPa-->Pa)
    mu2 = (metadata_T.viscVal(i))'; % row vector
    mu1_sqd = mu1.^2;
    mu2_sqd = mu2.^2;
    rho = 1000; % kg/m^3
    c_p2(:,p) = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity

    for m = 1:N_SNRdBs
        % adjust SNR
        [mechanics_mdl,mech_idx] = estimation_model.getSubmodel("model_MayoDataWNoise");
        mechanics_mdl.SNRdB = SNRdBs(m); % SNR=5dBW --> noise has 1/3 the power
        estimation_model.submodels(mech_idx) = {mechanics_mdl};

        for n = 1:N_nssamples
            % adjust SNR
            [mechanics_mdl,mech_idx] = estimation_model.getSubmodel("model_MayoDataWNoise");
            mechanics_mdl.seed = seed+n; % SNR=5dBW --> noise has 1/3 the power
            estimation_model.submodels(mech_idx) = {mechanics_mdl};

            % Solve estimation problem for RF
            estimation_model = estimation_model.solve(data_in);
%             assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
            c_hat(:,n,m,p) = estimation_model.data_out.c_dispersion;
            c_hat_mask(:,n,m,p) = estimation_model.data_out.c_mask;

            % Write progress to log file (append mode)
            fileID = fopen(logFile, 'a');
            dateTimeString_local = char(datetime('now', 'Format', 'HH:mm:ss'));
            fprintf(fileID, 'Started: p=%d, m=%d, n=%d, Time=%s, PID=%d\n', p, m, n, dateTimeString_local, pid);
            fclose(fileID);
        end
    end
end

if save_bool % fail safe
    dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
    save(fullfile(data_folder,problem_filename,sprintf("PhantomVNoise_sensitivity_%s.mat",dateTimeString)))
end

%% Load Data
% data_folder2 = data_folder;
% load(fullfile(data_folder,problem_filename,"PhantomVNoise_sensitivity_20250718_064016.mat"))
% data_folder = data_folder2;
% figure_folder = fullfile(data_folder,problem_filename,"Figures","PhantomVNoise_sensitivity");
% data_struct.c_hat = c_hat;
% data_struct.c_hat_mask = c_hat_mask;
% data_struct.f_ls = f_ls;
% data_struct.c_p2 = c_p2;

%% Visualize dispersion curves
% Filter to f_range
f_range = [100,600]; % [Hz]
f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);
f_ls = f_ls(f_ls_idx);
c_hat = c_hat(f_ls_idx,:,:,:);
c_hat_mask = squeeze(all(c_hat_mask(f_ls_idx,:,:,:),2));
% c_p = c_p(f_ls_idx,:);
% c_p_mask = c_p_mask(f_ls_idx,:);
c_p2 = c_p2(f_ls_idx,:);

% compute stats
c_hat_temp = c_hat;
c_hat_temp(c_hat_temp==Inf) = NaN;
c_hat_mean = squeeze(mean(c_hat_temp,2,"omitnan"));
c_hat_std = squeeze(std(c_hat_temp,1,2,"omitnan"));
T = metadata_T; % alias the table
lb = [114,147,203]/255;   % light‑blue tint for shading
db = [57,106,177]/255;    % dark‑blue for mean line
gp_orange = [0.8500, 0.3250, 0.0980];    % Hex #f7f93c, bright gem-yellow :contentReference[oaicite:1]{index=1}
gp_purple = [102, 23, 204] / 255;   % Hex #6617cc, rich gem-purple :contentReference[oaicite:2]{index=2}

xlims = f_range;
ylims = [0 10];

% % figure loop
% f = figure(16);
% for p = 1:Np
%     i = Is(p);
%     for m = 1:N_SNRdBs
%     
%         % % Figure: Dispersion Curve
%         subplot(Np,N_SNRdBs,m+(p-1)*N_SNRdBs)
%             
%         c_hat_mask_mp = c_hat_mask(:,m,p);
%         chm = c_hat_mean(c_hat_mask_mp,m,p);
%         chs = c_hat_std(c_hat_mask_mp,m,p);
% %         c_p_mask_p = c_p_mask(:,p);
% %         c_p_p = c_p(:,p);
%         c_p2_p = c_p2(:,p);
%         SNRdB = SNRdBs(m); % SNR=5dBW --> noise has 1/3 the power
%     
%         h = fill( [f_ls(c_hat_mask_mp), fliplr(f_ls(c_hat_mask_mp))], ...
%               [chm' + chs', fliplr(chm' - chs')], ...
%               lb, 'EdgeColor', 'none');  % gray-ish shaded region
%         set(h, 'FaceAlpha', 0.5);
%         hold on
%         plot(f_ls(c_hat_mask_mp), chm,'Color',db, 'LineWidth', 1.5);
%         if p ==1
%             title(sprintf("SNR=%.0f dB",SNRdB))
%         end
%     
%         % plot theoretical dispersion curve
% %         plot(f_ls(c_p_mask_p),c_p(c_p_mask_p),'LineWidth', 1.5,'Color',gp_orange)
%     
%         % plot analytical dispersion curve
%         plot(f_ls,c_p2_p,'--','Color',gp_purple)
%     
%         ylim(ylims)
%         xlim(xlims)
%         hold off
% %         legend("std","mean",'KVanalytical','Location','southeast')
%     %     title(sprintf("SNR=%.0f dB",SNRdB))
%         xlabel("frequency (Hz)") % cycles/sec
%         if m==1
%             ylabel({strcat('\bf\fontsize{14}i=',num2str(i)),'\rm\fontsize{11}phase velocity (m/s)'}, 'Interpreter','tex')
%         else
%             ylabel("phase velocity (m/s)")
%         end
%     end
% end
% 
% 
% 
% % f.Position(3:4) = [400*(N_SNRdBs+1) 900];
% cha = c_hat_angles;
% Rthresh = dispersion_mdl.voltage_ratio_threshold; % fraction (not dB)
% sgtitle(sprintf("Dispersion Curve; Additive White Gaussian Noise: PW=[%.0f,%.0f,%.0f]deg; R_{thresh}=%.2f",cha(1),cha(2),cha(3),Rthresh))
% % tightfig;
% if save_bool
%     dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
%     print(gcf, fullfile(figure_folder,sprintf('wgn_SNRdBs_allSamples_%s.png',dateTimeString)), '-dpng', '-r300')
% end
