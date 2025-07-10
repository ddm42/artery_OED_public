% Daniel Michael - ddm42
%
% Purpose: to investigate which prios samples are resulting in the
% oscillatory dispersion curves to see if there is a trend between any of
% the variables.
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

% Unpack matfileObj
varlist = who(matfileObj);
reqVars = {'angles','experimental_modelA','metadata_T_all','RF_all'};
assert(all(ismember(reqVars, varlist)))

[Nz,Nx,NT,N_mu,N_psi,Nl] = size(matfileObj,'RF_all');
experimental_modelA = matfileObj.experimental_modelA;
metadata_T = matfileObj.metadata_T_all;
dataset_all = matfileObj.dataset_all;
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
fft_mdl.QuadrantFilter = 2;

%% Dispersion Model
dispersion_mdl = model_DispersionCurve();
dispersion_mdl.flip_frequencies = 1;
dispersion_mdl.flip_dispersion = 1;
f_range = [100,600]; % [min,max] Hz

%% Define lvec
% Define l_EC
c_hat_angles = [2,15,-5,-14,10]; % experts use -4, 0, 4°
N_l = length(c_hat_angles);
lvec = zeros(1,N_l);
for i = 1:N_l
    lvec(i) = find(angles_temp==pi/180*c_hat_angles(i));
end

%% Solve all dispersion curves
verbose=0;

% Combine submodels
estimation_model = model_SuperModel({iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl});

% create data_in
data_in = experimental_modelA.data_out;
data_in.verbose = verbose;

% solve one time
RF = zeros(Nz,Nx,NT);
for l=lvec
    RF = RF + squeeze(matfileObj.RF_all(:,:,:,1,1,l));
end
data_in.RF = RF;
estimation_model = estimation_model.solve(data_in);
f_ls = estimation_model.data_out.f_ls;
f_range_mask = f_ls >= f_range(1) & f_ls <= f_range(2);

% solve loop
N_f = length(estimation_model.data_out.c_dispersion);
c_hat = zeros(N_f,N_mu);
c_hat_mask = zeros(N_f,N_mu,"logical");
c_p = zeros(N_f,N_mu);
c_p_mask = zeros(N_f,N_mu,"logical");
progressbar(0)
for i = 1:N_mu

    % Build RF_i
    j=1;
    RF_i = zeros(Nz,Nx,NT);
    for l=lvec
        RF_i = RF_i + squeeze(matfileObj.RF_all(:,:,:,i,j,l));
    end
    
    % Solve estimation problem for RF
    data_in.RF = RF_i;
    estimation_model = estimation_model.solve(data_in);
    assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
    c_hat(:,i) = estimation_model.data_out.c_dispersion;
    c_hat_mask(:,i) = estimation_model.data_out.c_mask;
    
    % Calculate theoretical dispersion curve
    supermodel = model_SuperModel([estimation_model.submodels,experimental_modelA.submodels]);
%     dataset_i = metadataToVDataset(metadata_T,dataset_all,metadata_T(1,:));
    [c_p(:,i),~,~] = getTheoreticalDispersion(supermodel,matfileObj.dataset_all(:,:,i));

    progressbar(i/N_mu)

end
progressbar(1)

% Filter to f_range
c_hat = c_hat(f_range_mask,:);
c_hat_mask = c_hat_mask(f_range_mask,:);
f_ls = f_ls(f_range_mask);
c_p = c_p(f_range_mask,:);
c_p_mask = c_p_mask(f_range_mask,:);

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
% figure(6)
% fft_mdl.visualize_spacetime();
% title("Observed Particle Velocities")

%% Visualize kspace velocities
% figure(7)
% fft_mdl.visualize_kspace();
% 
% figure(9)
% fft_mdl.visualize_kspace(1);

%% Visualize dispersion curve
% % figure(8)
% dispersion_mdl.visualize_dispersion_curve(1);
% hold on
% 
% % plot theoretical dispersion curve
% plot(f_ls,c_p)
% title("Dispersion Curve")
% % plot([-100 -100],[0 30],'--r')
% % plot([-600 -600],[0 30],'--r')
% ylim([0 30])
% xlim([100 600])
% legend('estimated','theoretical')
% hold off

%% Analytical Dispersion Curve
% calculate theoretical dispersion curve
w_ls = 2*pi*(f_ls)'; % column vector
w_ls_sqd = w_ls.^2;
mu1 = 1000*(metadata_T.elasVal)'; % row vector (CONVERT kPa-->Pa)
mu2 = (metadata_T.viscVal)'; % row vector
mu1_sqd = mu1.^2;
mu2_sqd = mu2.^2;
rho = 1000; % kg/m^3
c_p2 = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity

num = rho.*w_ls_sqd.*(sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd)-mu1);
dnm = 2*(mu1_sqd+w_ls_sqd.*mu2_sqd);
attenuation = sqrt(num./dnm);

%% Visualize dispersion curves
% define figure folder
figure_folder = fullfile(data_folder,problem_filename,"Figures","oscillatoryDispersion");

f = figure(15);
T = metadata_T;
osclvl = [1,1,2, 1,0,1, 2,1,2, 0,0,2, 0,0,2]';
att400 = attenuation(f_ls==400,:)';
T = addvars(T,att400,osclvl);
for i = 1:15
    subplot(5, 3, i);
    
    % plot observed dispersion curve
    c_hat_mask_i = c_hat_mask(:,i);
    plot(f_ls(c_hat_mask_i),c_hat(c_hat_mask_i,i),'LineWidth',2)
    hold on
    
    % plot theoretical dispersion curve
    c_p_mask_i = c_p_mask(:,i);
    plot(f_ls(c_p_mask_i),c_p(c_p_mask_i,i),':r','LineWidth',2)

    % plot analytical dispersion curve
    plot(f_ls,c_p2(:,i),'--')

    % axis titles
%     title("Dispersion Curve")
    title(sprintf("i=%.0f; mu1=%.0f; mu2=%.1f; F/N=%.0f; vPos=%.0f; nslvl=%.0f; osclvl=%.0f",i,T.elasVal(i),T.viscVal(i),T.fnum(i),T.vertPos(i),T.nslvl(i),T.osclvl(i)))
    xlabel("frequency (Hz)") % cycles/sec
    ylabel("phase velocity (m/s)");
    % plot([-100 -100],[0 30],'--r')
    % plot([-600 -600],[0 30],'--r')
    ylim([0 9])
    xlim([100 600])
    legend('withUSnoise','phantomVelocities','KVanalytical','Location','southeast')
    hold off

end
f.Position(3:4) = [1500 900];
% sgtitle("Dispersion Curves")
% tightfig;
Rthresh=dispersion_mdl.voltage_ratio_threshold;
if save_bool
    print(gcf, fullfile(figure_folder,sprintf('oscillations_Rvt%.2f.png',Rthresh)), '-dpng', '-r300')
end


%% Postprocess
corr_mat = corr(table2array(T));
figure(16)
imagesc(corr_mat)
colorbar
title("correlation matrix")
xlabel("features")
ylabel("features")