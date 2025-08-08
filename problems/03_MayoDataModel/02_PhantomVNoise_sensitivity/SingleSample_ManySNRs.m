% Daniel Michael - ddm42
%
% Purpose: sensitivity analysis of white noise in RF signal
clc; clear;

i = 15; % 
SNRdBs = [10,20,30,40,50];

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
c_hat_angles = [-4,0,4]; % experts use -4, 0, 4°
N_l = length(c_hat_angles);
lvec = zeros(1,N_l);
for l = 1:N_l
    lvec(l) = find(angles_temp==pi/180*c_hat_angles(l));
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
f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);

fft_mdl = estimation_model.getSubmodel("model_FFT");
[Nk_up,Nf_up] = size(fft_mdl.data_out.vm_kspace_up);

[Nxv,Nzv] = size(fft_mdl.data_out.vm_spacetime);

% Calculate theoretical dispersion curve
supermodel = model_SuperModel([estimation_model.submodels,experimental_modelA.submodels]);
%     dataset_i = metadataToVDataset(metadata_T,dataset_all,metadata_T(1,:));
c_p = getTheoreticalDispersion(supermodel,dataset_all(:,:,i));
c_p = c_p(f_ls_idx);
c_p_mask = c_p_mask(f_ls_idx);

% %% Analytical Dispersion Curve
% calculate theoretical dispersion curve
w_ls = 2*pi*(f_ls)'; % column vector
w_ls_sqd = w_ls.^2;
mu1 = 1000*(metadata_T.elasVal(i))'; % row vector (CONVERT kPa-->Pa)
mu2 = (metadata_T.viscVal(i))'; % row vector
mu1_sqd = mu1.^2;
mu2_sqd = mu2.^2;
rho = 1000; % kg/m^3
c_p2 = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity
c_p2 = c_p2(f_ls_idx);

% Build RF_i
j=1;
RF_i = zeros(Nz,Nx,NT);
for l=lvec
    RF_i = RF_i + squeeze(matfileObj.RF_all(:,:,:,i,j,l));
end


%% solve and plot
% define figure folder
figure_folder = fullfile(data_folder,problem_filename,"Figures","sensitivity_analysis");

% choose noise levels
% SNRdBs = [30,40,50];
N_SNRdBs = length(SNRdBs);

% initialize variables
N_nssamples = 15; % number of white noise samples used
N_f = length(estimation_model.data_out.c_dispersion);
c_hat = zeros(N_f,N_nssamples,N_SNRdBs);
c_hat_mask = zeros(N_f,N_nssamples,N_SNRdBs,'logical');
Vspectrum = zeros(Nk_up,Nf_up,N_SNRdBs);
Vspacetime = zeros(Nxv,Nzv,N_SNRdBs);

% solve loop
for m = 1:N_SNRdBs
    for n = 1:N_nssamples
        % Add white noise
        SNRdB = SNRdBs(m); % SNR=5dBW --> noise has 1/3 the power
        signalpower = 'measured';
        powertype = 'dB';
        data_in.RF = awgn(RF_i,SNRdB,signalpower,seed+n,powertype);
    
        % Solve estimation problem for RF
        estimation_model = estimation_model.solve(data_in);
        assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
        c_hat(:,n,m) = estimation_model.data_out.c_dispersion;
        c_hat_mask(:,n,m) = estimation_model.data_out.c_mask;

        if n == 1
            fft_mdl = estimation_model.getSubmodel("model_FFT");
            Vspectrum(:,:,m) = abs(fft_mdl.data_out.vm_kspace_up);
            f_ls_up = fft_mdl.data_out.f_ls_up;
            k_ls_up = fft_mdl.data_out.k_ls_up;

            Vspacetime(:,:,m) = fft_mdl.data_out.vm_spacetime;
            Vts = fft_mdl.data_out.ts;
            Vxs = fft_mdl.data_out.xs;
        end
    end
end

% Filter to f_range
c_hat = c_hat(f_ls_idx,:,:);
f_ls = estimation_model.data_out.f_ls;
f_ls = f_ls(f_ls_idx);
c_hat_mask = squeeze(all(c_hat_mask(f_ls_idx,:,:),2));

f_ls_up_idx = f_ls_up<=f_range(2) & f_ls_up>=-f_range(2);
f_ls_up = f_ls_up(f_ls_up_idx);
Vspectrum = Vspectrum(:,f_ls_up_idx,:);

%% Visualize dispersion curves
c_hat_mean = squeeze(mean(c_hat,2));
c_hat_std = squeeze(std(c_hat,1,2));
T = metadata_T; % alias the table
lb = [114,147,203]/255;   % light‑blue tint for shading
db = [57,106,177]/255;    % dark‑blue for mean line
gp_orange = [0.8500, 0.3250, 0.0980];    % Hex #f7f93c, bright gem-yellow :contentReference[oaicite:1]{index=1}
gp_purple = [102, 23, 204] / 255;   % Hex #6617cc, rich gem-purple :contentReference[oaicite:2]{index=2}

xlims = [100 600];
ylims = [0 12];

% figure loop
Vsmn = min( Vspectrum(:) );
Vsmx = max( Vspectrum(:) );
f = figure(15);
for m = 1:N_SNRdBs

    % % Figure: Velocity
    subplot(3,N_SNRdBs+1,m);

    SNRdB = SNRdBs(m); % SNR=5dBW --> noise has 1/3 the power

    imagesc(Vxs,Vts,Vspacetime(:,:,m));
    xlabel('time (s)')
    if m==1
        ylabel({'\bf\fontsize{14}Particle Velocity','\rm\fontsize{11}x-position along transducer (m)'}, 'Interpreter','tex')
    else
        ylabel('x-position along transducer (m)')
    end
    clrbr = colorbar;
    clrbr.Label.String = 'velocity (m/s)';
    clrbr.Label.FontSize = 11;
    title(sprintf("SNR=%.0f dB",SNRdB))

    % % Figure: Velocity Spectrum
    subplot(3,N_SNRdBs+1,m+(N_SNRdBs+1));

    imagesc(f_ls_up,k_ls_up,Vspectrum(:,:,m),[Vsmn Vsmx]);
    set(gca, 'YDir', 'normal');
    ylim([-650 650])
    xlabel('frequency (Hz)')
    if m==1
        ylabel({'\bf\fontsize{14}Spectrum Magnitude','\rm\fontsize{11}wavenumber (cycles/m)'}, 'Interpreter','tex')
    else
        ylabel('wavenumber (cycles/m)')
    end
    clrbr = colorbar;
    clrbr.Label.String = 'magnitude (m/s)';
    clrbr.Label.FontSize = 11;
%     title(sprintf("SNR=%.0f dB",SNRdB))

    % % Figure: Dispersion Curve
    subplot(3,N_SNRdBs+1,m+2*(N_SNRdBs+1))

    c_hat_mask_m = c_hat_mask(:,m);
    chm = c_hat_mean(c_hat_mask_m,m);
    chs = c_hat_std(c_hat_mask_m,m);
    SNRdB = SNRdBs(m); % SNR=5dBW --> noise has 1/3 the power

    h = fill( [f_ls(c_hat_mask_m), fliplr(f_ls(c_hat_mask_m))], ...
          [chm' + chs', fliplr(chm' - chs')], ...
          lb, 'EdgeColor', 'none');  % gray-ish shaded region
    set(h, 'FaceAlpha', 0.5);
    hold on
    plot(f_ls(c_hat_mask_m), chm,'Color',db, 'LineWidth', 1.5);

    % plot theoretical dispersion curve
    plot(f_ls(c_p_mask),c_p(c_p_mask),'LineWidth', 1.5,'Color',gp_orange)

    % plot analytical dispersion curve
    plot(f_ls,c_p2,'--','Color',gp_purple)

    ylim(ylims)
    xlim(xlims)
    hold off
    legend("std","mean",'phantomVelocities','KVanalytical','Location','southeast')
%     title(sprintf("SNR=%.0f dB",SNRdB))
    xlabel("frequency (Hz)") % cycles/sec
    if m==1
        ylabel({'\bf\fontsize{14}Dispersion Curve','\rm\fontsize{11}phase velocity (m/s)'}, 'Interpreter','tex')
    else
        ylabel("phase velocity (m/s)")
    end
end

% % Plot Pure Signal
% Don't add white noise
data_in.RF = RF_i;
    
% Solve estimation problem for RF
estimation_model = estimation_model.solve(data_in);
assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
c_hat_pure = estimation_model.data_out.c_dispersion;
c_hat_mask_pure = estimation_model.data_out.c_mask;
fft_mdl = estimation_model.getSubmodel("model_FFT");
Vspectrum_pure = abs(fft_mdl.data_out.vm_kspace_up);
Vspacetime_pure = fft_mdl.data_out.vm_spacetime;

% Filter to f_range
c_hat_pure = c_hat_pure(f_ls_idx);
c_hat_mask_pure = c_hat_mask_pure(f_ls_idx);
Vspectrum_pure = Vspectrum_pure(:,f_ls_up_idx);

% % Figure: Velocity
m=N_SNRdBs+1;
subplot(3,N_SNRdBs+1,m);

imagesc(Vxs,Vts,Vspacetime_pure);
xlabel('time (s)')
if m==1
    ylabel({'\bf\fontsize{14}Particle Velocity','\rm\fontsize{11}x-position along transducer (m)'}, 'Interpreter','tex')
else
    ylabel('x-position along transducer (m)')
end
clrbr = colorbar;
clrbr.Label.String = 'velocity (m/s)';
clrbr.Label.FontSize = 11;
title("Pure Signal")

% % Figure: Velocity Spectrum
subplot(3,N_SNRdBs+1,m+(N_SNRdBs+1));

imagesc(f_ls_up,k_ls_up,Vspectrum_pure,[Vsmn Vsmx]);
set(gca, 'YDir', 'normal');
ylim([-650 650])
xlabel('frequency (Hz)')
if m==1
    ylabel({'\bf\fontsize{14}Spectrum Magnitude','\rm\fontsize{11}wavenumber (cycles/m)'}, 'Interpreter','tex')
else
    ylabel('wavenumber (cycles/m)')
end
clrbr = colorbar;
clrbr.Label.String = 'magnitude (m/s)';
clrbr.Label.FontSize = 11;
%     title(sprintf("SNR=%.0f dB",SNRdB))

% % Figure: Dispersion Curve
subplot(3,N_SNRdBs+1,m+2*(N_SNRdBs+1))

c_hat_mask_m = c_hat_mask_pure;
chm = c_hat_pure;

plot(f_ls(c_hat_mask_m), chm(c_hat_mask_m),'Color',db, 'LineWidth', 1.5);
hold on

% plot theoretical dispersion curve
plot(f_ls(c_p_mask),c_p(c_p_mask),'LineWidth', 1.5,'Color',gp_orange)

% plot analytical dispersion curve
plot(f_ls,c_p2,'--','Color',gp_purple)

ylim(ylims)
xlim(xlims)
hold off
legend("pure signal",'phantomVelocities','KVanalytical','Location','southeast')
%     title(sprintf("SNR=%.0f dB",SNRdB))
xlabel("frequency (Hz)") % cycles/sec
if m==1
    ylabel({'\bf\fontsize{14}Dispersion Curve','\rm\fontsize{11}phase velocity (m/s)'}, 'Interpreter','tex')
else
    ylabel("phase velocity (m/s)")
end




% f.Position(3:4) = [400*(N_SNRdBs+1) 900];
cha = c_hat_angles;
sgtitle(sprintf("White Gaussian Noise: i=%.0f; PW=[%.0f,%.0f,%.0f]deg",i,cha(1),cha(2),cha(3)))
% tightfig;
if save_bool
    print(gcf, fullfile(figure_folder,sprintf('wgn_SNRdBs_i%.0f.png',i)), '-dpng', '-r300')
end








