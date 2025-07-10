% Daniel Michael - ddm42
%
% Purpose: sensitivity analysis of white noise in RF signal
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

%% solve loop
SNRdBs = [5,10,15,20,25];
for i = 1:1

    j=1;
    RF = zeros(Nz,Nx,NT);
    for l=lvec
        RF = RF + squeeze(matfileObj.RF_all(:,:,:,i,j,l));
    end
    RF_saved = RF;
    data_in.RF = RF;
    estimation_model = estimation_model.solve(data_in);

    for SNRdB = SNRdBs
        % Noisy Solve
        % SNRdB = 20;
        seed = 30;
        signalpower = 'measured';
        powertype = 'dB';
        RFw = awgn(RF_saved,SNRdB,signalpower,seed,powertype);
        RFw_saved = RFw;
        data_in.RF = RFw;
        estimation_modelw = estimation_model;
        estimation_modelw = estimation_modelw.solve(data_in);
        
        % make directory
        figure_folder = fullfile(data_folder,problem_filename,"Figures","WhiteNoiseEffects",sprintf('i_%.0f',i),sprintf('SNR%.0fdB',SNRdB));
        [status,msg,msgID] = mkdir(figure_folder);
        if ~status
            fprintf("%s\n",msg)
            fprintf(msgID)
        end
        
        % Make Plot
        
        figure(100)
        fig_rows = 3;
        fig_cols = 4;
        
        % RF Plots
        RF = squeeze(RF_saved(:,:,1)); % first time step
        RFw = squeeze(RFw_saved(:,:,1)); % first time step
        imgen_mdl = experimental_modelA.getSubmodel("model_ImageGeneration");
        xs = imgen_mdl.data_out.xs;
        zs = imgen_mdl.data_out.zs;
        fs_x = 1/(xs(2)-xs(1)); % 1/m
        fs_z = 1/(zs(2)-zs(1)); % 1/m
        
        [M,N] = size(RF);
        w = wgn(M,N,1,1,seed);
        
        [RF_spec,fx,fz] = easyFFT2(RF,fs_x,fs_z,M,N);
        [RFw_spec,~,~] = easyFFT2(RFw,fs_x,fs_z,M,N);
        [w_spec,~,~] = easyFFT2(w,fs_x,fs_z,M,N);
        
        % subplot(fig_rows,fig_cols,1);
        % imagesc(xs,zs,RF)
        % title("RF")
        % xlabel("lateral position (m)")
        % ylabel("depth (m)")
        % subplot(fig_rows,fig_cols,2);
        % imagesc(xs,zs,RFw)
        % title(sprintf("RF; %.0f dB",SNRdB))
        % xlabel("lateral position (m)")
        % ylabel("depth")
        % subplot(fig_rows,fig_cols,3);
        % imagesc(fx,fz,abs(RF_spec))
        % title("RF Spectrum")
        % xlabel("wavenumber [cycles/m]")
        % ylabel("wavenumber [cycles/m]")
        % set(gca, 'YDir', 'normal');
        % subplot(fig_rows,fig_cols,4);
        % imagesc(fx,fz,abs(RFw_spec))
        % title(sprintf("RF Spectrum; %.0f dB",SNRdB))
        % xlabel("wavenumber [cycles/m]")
        % ylabel("wavenumber [cycles/m]")
        % set(gca, 'YDir', 'normal');
        % figure(5)
        % imagesc(fx,fz,abs(w_spec))
        % title("Noise Spectrum")
        % colorbar
        
        % RF Plots (fast-slow time)
        RF = squeeze(RF_saved(:,1,:)); % first time step
        RFw = squeeze(RFw_saved(:,1,:)); % first time step
        imgen_mdl = experimental_modelA.getSubmodel("model_ImageGeneration");
        ts = imgen_mdl.data_out.ts;
        zs = imgen_mdl.data_out.zs;
        fs_t = 1/(ts(2)-ts(1)); % 1/m
        fs_z = 1/(zs(2)-zs(1)); % 1/m
        
        [M,N] = size(RF);
        w = wgn(M,N,1,1,seed);
        padfactor = 10;
        
        [RF_spec,ft,fz] = easyFFT2(RF,fs_t,fs_z,M*padfactor,N*padfactor);
        [RFw_spec,~,~] = easyFFT2(RFw,fs_t,fs_z,M*padfactor,N*padfactor);
        % [w_spec,~,~] = easyFFT2(w,fs_t,fs_z,M,N);
        
        % subplot(fig_rows,fig_cols,1);
        % imagesc(ts,zs,RF)
        % title("RF")
        % xlabel("slow-time (s)")
        % ylabel("depth (m)")
        % subplot(fig_rows,fig_cols,2);
        % imagesc(ts,zs,RFw)
        % title(sprintf("RF; %.0f dB",SNRdB))
        % xlabel("slow-time (s)")
        % ylabel("depth (m)")
        % subplot(fig_rows,fig_cols,3);
        % imagesc(ft,fz,abs(RF_spec))
        % title("RF Spectrum")
        % xlabel("Doppler Frequency [Hz]")
        % ylabel("wavenumber [cycles/m]")
        % set(gca, 'YDir', 'normal');
        % subplot(fig_rows,fig_cols,4);
        % imagesc(ft,fz,abs(RFw_spec))
        % title(sprintf("RF Spectrum; %.0f dB",SNRdB))
        % xlabel("Doppler Frequency [Hz]")
        % ylabel("wavenumber [cycles/m]")
        % set(gca, 'YDir', 'normal');
        
        % IQ Demod Plots
        iqdemod_mdl = estimation_model.getSubmodel("model_IQdemod");
        xs = imgen_mdl.data_out.xs;
        zs = iqdemod_mdl.data_out.zs;
        fs_x = 1/(xs(2)-xs(1)); % 1/m
        fs_z = 1/(zs(2)-zs(1)); % 1/m
        IQ = iqdemod_mdl.data_out.IQ;
        IQ = IQ(:,:,1);
        iqdemod_mdlw = estimation_modelw.getSubmodel("model_IQdemod");
        IQw = iqdemod_mdlw.data_out.IQ;
        IQw = IQw(:,:,1);
        
        [M,N] = size(IQ);
        w = wgn(M,N,1,1,seed);
        
        [IQ_spec,fx,fz] = easyFFT2(IQ,fs_x,fs_z,M*padfactor,N*padfactor);
        [IQw_spec,~,~] = easyFFT2(IQw,fs_x,fs_z,M*padfactor,N*padfactor);
        [w_spec,~,~] = easyFFT2(w,fs_x,fs_z,M,N);
        
        % subplot(fig_rows,fig_cols,1);
        % imagesc(xs,zs,abs(IQ))
        % title("IQ")
        % xlabel("lateral position (m)")
        % ylabel("depth (m)")
        % subplot(fig_rows,fig_cols,2);
        % imagesc(xs,zs,abs(IQw))
        % title(sprintf("IQ; %.0f dB",SNRdB))
        % xlabel("lateral position (m)")
        % ylabel("depth (m)")
        % subplot(fig_rows,fig_cols,3);
        % imagesc(fx,fz,abs(IQ_spec))
        % title("IQ Spectrum")
        % xlabel("wavenumber [cycles/m]")
        % ylabel("wavenumber [cycles/m]")
        % set(gca, 'YDir', 'normal');
        % subplot(fig_rows,fig_cols,4);
        % imagesc(fx,fz,abs(IQw_spec))
        % title(sprintf("IQ Spectrum; %.0f dB",SNRdB))
        % xlabel("wavenumber [cycles/m]")
        % ylabel("wavenumber [cycles/m]")
        % set(gca, 'YDir', 'normal');
        
        
        % IQ Demod Plots (fast-slow time)
        iqdemod_mdl = estimation_model.getSubmodel("model_IQdemod");
        ts = imgen_mdl.data_out.ts;
        zs = iqdemod_mdl.data_out.zs;
        fs_t = 1/(ts(2)-ts(1)); % 1/m
        fs_z = 1/(zs(2)-zs(1)); % 1/m
        IQ = iqdemod_mdl.data_out.IQ;
        IQ = squeeze(IQ(:,1,:));
        iqdemod_mdlw = estimation_modelw.getSubmodel("model_IQdemod");
        IQw = iqdemod_mdlw.data_out.IQ;
        IQw = squeeze(IQw(:,1,:));
        
        [M,N] = size(IQ);
        w = wgn(M,N,1,1,seed);
        
        [IQ_spec,ft,fz] = easyFFT2(IQ,fs_t,fs_z,M*padfactor,N*padfactor);
        [IQw_spec,~,~] = easyFFT2(IQw,fs_t,fs_z,M*padfactor,N*padfactor);
        % [w_spec,~,~] = easyFFT2(w,fs_t,fs_z,M,N);
        
        subplot(fig_rows,fig_cols,1);
        imagesc(ts,zs,abs(IQ))
        title("IQ")
        xlabel("slow-time (s)")
        ylabel("depth (m)")
        colorbar
        subplot(fig_rows,fig_cols,2);
        imagesc(ts,zs,abs(IQw))
        title(sprintf("IQ; %.0f dB",SNRdB))
        xlabel("slow-time (s)")
        ylabel("depth (m)")
        colorbar
        subplot(fig_rows,fig_cols,3);
        imagesc(ft,fz,abs(IQ_spec))
        title("IQ Spectrum")
        xlabel("Doppler Frequency [Hz]")
        ylabel("wavenumber [cycles/m]")
        set(gca, 'YDir', 'normal');
        colorbar
        subplot(fig_rows,fig_cols,4);
        imagesc(ft,fz,abs(IQw_spec))
        title(sprintf("IQ Spectrum; %.0f dB",SNRdB))
        xlabel("Doppler Frequency [Hz]")
        ylabel("wavenumber [cycles/m]")
        set(gca, 'YDir', 'normal');
        colorbar
        
        
        % Particle Velocity (single-timestep)
        atcr_mdl = estimation_model.getSubmodel("model_Autocorrelation");
        xs = imgen_mdl.data_out.xs;
        zs = atcr_mdl.data_out.zs;
        vm = atcr_mdl.data_out.vm;
        vm = squeeze(vm(:,:,1));
        atcr_mdlw = estimation_modelw.getSubmodel("model_Autocorrelation");
        vmw = atcr_mdlw.data_out.vm;
        vmw = squeeze(vmw(:,:,1));
        
        subplot(fig_rows,fig_cols,5);
        imagesc(xs,zs,vm)
        title("V particle velocity")
        xlabel("lateral position (m)")
        ylabel("depth (m)")
        colorbar
        subplot(fig_rows,fig_cols,6);
        imagesc(xs,zs,vmw)
        title(sprintf("V particle velocity; %.0f dB",SNRdB))
        xlabel("lateral position (m)")
        ylabel("depth (m)")
        colorbar
        
        % Particle Velocity (spacetime and Kspace)
        fft_mdl = estimation_model.getSubmodel("model_FFT");
        fft_mdlw = estimation_modelw.getSubmodel("model_FFT");
        
        subplot(fig_rows,fig_cols,7);
        fft_mdl.visualize_spacetime()
        title("V Space vs. Time")
        subplot(fig_rows,fig_cols,8);
        fft_mdlw.visualize_spacetime()
        title("V Space vs. Time")
        
        subplot(fig_rows,fig_cols,9);
        fft_mdl.visualize_kspace()
        subplot(fig_rows,fig_cols,10);
        fft_mdlw.visualize_kspace()
        
        % Dispersion Curve
        dispersion_mdl = estimation_model.getSubmodel("model_DispersionCurve");
        dispersion_mdlw = estimation_modelw.getSubmodel("model_DispersionCurve");
        
        subplot(fig_rows,fig_cols,11);
        dispersion_mdl.visualize_dispersion_curve()
        title('Dispersion Curve')
        xlim([100 600])
        yl = ylim;
        subplot(fig_rows,fig_cols,12);
        dispersion_mdlw.visualize_dispersion_curve()
        title('Dispersion Curve')
        xlim([100 600])
        ylim(yl); 
        
        sgtitle(sprintf("White Gaussian Noise: i=%.0f; SNR=%.0fdB",i,SNRdB))
        if save_bool
            print(gcf, fullfile(figure_folder,sprintf('subplots_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
        end
    end
end



% %% RF Plots
% RF = squeeze(RF_saved(:,:,1)); % first time step
% RFw = squeeze(RFw_saved(:,:,1)); % first time step
% imgen_mdl = experimental_modelA.getSubmodel("model_ImageGeneration");
% xs = imgen_mdl.data_out.xs;
% zs = imgen_mdl.data_out.zs;
% fs_x = 1/(xs(2)-xs(1)); % 1/m
% fs_z = 1/(zs(2)-zs(1)); % 1/m
% 
% [M,N] = size(RF);
% w = wgn(M,N,1,1,seed);
% 
% [RF_spec,fx,fz] = easyFFT2(RF,fs_x,fs_z,M,N);
% [RFw_spec,~,~] = easyFFT2(RFw,fs_x,fs_z,M,N);
% [w_spec,~,~] = easyFFT2(w,fs_x,fs_z,M,N);
% 
% figure(1)
% imagesc(xs,zs,RF)
% title("RF")
% xlabel("lateral position (m)")
% ylabel("depth (m)")
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('RFzx_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(2)
% imagesc(xs,zs,RFw)
% title(sprintf("RF; %.0f dB",SNRdB))
% xlabel("lateral position (m)")
% ylabel("depth")
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('RFzx_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% figure(3)
% imagesc(fx,fz,abs(RF_spec))
% title("RF Spectrum")
% xlabel("wavenumber [cycles/m]")
% ylabel("wavenumber [cycles/m]")
% set(gca, 'YDir', 'normal');
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('RFzxSpec_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(4)
% imagesc(fx,fz,abs(RFw_spec))
% title(sprintf("RF Spectrum; %.0f dB",SNRdB))
% xlabel("wavenumber [cycles/m]")
% ylabel("wavenumber [cycles/m]")
% set(gca, 'YDir', 'normal');
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('RFzxSpec_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% % figure(5)
% % imagesc(fx,fz,abs(w_spec))
% % title("Noise Spectrum")
% % colorbar
% 
% %% RF Plots (fast-slow time)
% RF = squeeze(RF_saved(:,1,:)); % first time step
% RFw = squeeze(RFw_saved(:,1,:)); % first time step
% imgen_mdl = experimental_modelA.getSubmodel("model_ImageGeneration");
% ts = imgen_mdl.data_out.ts;
% zs = imgen_mdl.data_out.zs;
% fs_t = 1/(ts(2)-ts(1)); % 1/m
% fs_z = 1/(zs(2)-zs(1)); % 1/m
% 
% [M,N] = size(RF);
% w = wgn(M,N,1,1,seed);
% padfactor = 10;
% 
% [RF_spec,ft,fz] = easyFFT2(RF,fs_t,fs_z,M*padfactor,N*padfactor);
% [RFw_spec,~,~] = easyFFT2(RFw,fs_t,fs_z,M*padfactor,N*padfactor);
% [w_spec,~,~] = easyFFT2(w,fs_t,fs_z,M,N);
% 
% figure(6)
% imagesc(ts,zs,RF)
% title("RF")
% xlabel("slow-time (s)")
% ylabel("depth (m)")
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('RFzt_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(7)
% imagesc(ts,zs,RFw)
% title(sprintf("RF; %.0f dB",SNRdB))
% xlabel("slow-time (s)")
% ylabel("depth (m)")
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('RFzt_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% figure(8)
% imagesc(ft,fz,abs(RF_spec))
% title("RF Spectrum")
% xlabel("Doppler Frequency [Hz]")
% ylabel("wavenumber [cycles/m]")
% set(gca, 'YDir', 'normal');
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('RFztSpec_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(9)
% imagesc(ft,fz,abs(RFw_spec))
% title(sprintf("RF Spectrum; %.0f dB",SNRdB))
% xlabel("Doppler Frequency [Hz]")
% ylabel("wavenumber [cycles/m]")
% set(gca, 'YDir', 'normal');
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('RFztSpec_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% 
% %% IQ Demod Plots
% iqdemod_mdl = estimation_model.getSubmodel("model_IQdemod");
% xs = imgen_mdl.data_out.xs;
% zs = iqdemod_mdl.data_out.zs;
% fs_x = 1/(xs(2)-xs(1)); % 1/m
% fs_z = 1/(zs(2)-zs(1)); % 1/m
% IQ = iqdemod_mdl.data_out.IQ;
% IQ = IQ(:,:,1);
% iqdemod_mdlw = estimation_modelw.getSubmodel("model_IQdemod");
% IQw = iqdemod_mdlw.data_out.IQ;
% IQw = IQw(:,:,1);
% 
% [M,N] = size(IQ);
% w = wgn(M,N,1,1,seed);
% 
% [IQ_spec,fx,fz] = easyFFT2(IQ,fs_x,fs_z,M*padfactor,N*padfactor);
% [IQw_spec,~,~] = easyFFT2(IQw,fs_x,fs_z,M*padfactor,N*padfactor);
% [w_spec,~,~] = easyFFT2(w,fs_x,fs_z,M,N);
% 
% figure(11)
% imagesc(xs,zs,abs(IQ))
% title("IQ")
% xlabel("lateral position (m)")
% ylabel("depth (m)")
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('IQzx_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(12)
% imagesc(xs,zs,abs(IQw))
% title(sprintf("IQ; %.0f dB",SNRdB))
% xlabel("lateral position (m)")
% ylabel("depth (m)")
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('IQzx_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% figure(13)
% imagesc(fx,fz,abs(IQ_spec))
% title("IQ Spectrum")
% xlabel("wavenumber [cycles/m]")
% ylabel("wavenumber [cycles/m]")
% set(gca, 'YDir', 'normal');
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('IQzxSpec_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(14)
% imagesc(fx,fz,abs(IQw_spec))
% title(sprintf("IQ Spectrum; %.0f dB",SNRdB))
% xlabel("wavenumber [cycles/m]")
% ylabel("wavenumber [cycles/m]")
% set(gca, 'YDir', 'normal');
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('IQzxSpec_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% 
% 
% %% IQ Demod Plots (fast-slow time)
% iqdemod_mdl = estimation_model.getSubmodel("model_IQdemod");
% ts = imgen_mdl.data_out.ts;
% zs = iqdemod_mdl.data_out.zs;
% fs_t = 1/(ts(2)-ts(1)); % 1/m
% fs_z = 1/(zs(2)-zs(1)); % 1/m
% IQ = iqdemod_mdl.data_out.IQ;
% IQ = squeeze(IQ(:,1,:));
% iqdemod_mdlw = estimation_modelw.getSubmodel("model_IQdemod");
% IQw = iqdemod_mdlw.data_out.IQ;
% IQw = squeeze(IQw(:,1,:));
% 
% [M,N] = size(IQ);
% w = wgn(M,N,1,1,seed);
% 
% [IQ_spec,ft,fz] = easyFFT2(IQ,fs_t,fs_z,M*padfactor,N*padfactor);
% [IQw_spec,~,~] = easyFFT2(IQw,fs_t,fs_z,M*padfactor,N*padfactor);
% % [w_spec,~,~] = easyFFT2(w,fs_t,fs_z,M,N);
% 
% figure(16)
% imagesc(ts,zs,abs(IQ))
% title("IQ")
% xlabel("slow-time (s)")
% ylabel("depth (m)")
% colorbar
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('IQzt_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(17)
% imagesc(ts,zs,abs(IQw))
% title(sprintf("IQ; %.0f dB",SNRdB))
% xlabel("slow-time (s)")
% ylabel("depth (m)")
% colorbar
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('IQzt_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% figure(18)
% imagesc(ft,fz,abs(IQ_spec))
% title("IQ Spectrum")
% xlabel("Doppler Frequency [Hz]")
% ylabel("wavenumber [cycles/m]")
% set(gca, 'YDir', 'normal');
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('IQztSpec_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(19)
% imagesc(ft,fz,abs(IQw_spec))
% title(sprintf("IQ Spectrum; %.0f dB",SNRdB))
% xlabel("Doppler Frequency [Hz]")
% ylabel("wavenumber [cycles/m]")
% set(gca, 'YDir', 'normal');
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('IQztSpec_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% 
% 
% %% Particle Velocity (single-timestep)
% atcr_mdl = estimation_model.getSubmodel("model_Autocorrelation");
% xs = imgen_mdl.data_out.xs;
% zs = atcr_mdl.data_out.zs;
% vm = atcr_mdl.data_out.vm;
% vm = squeeze(vm(:,:,1));
% atcr_mdlw = estimation_modelw.getSubmodel("model_Autocorrelation");
% vmw = atcr_mdlw.data_out.vm;
% vmw = squeeze(vmw(:,:,1));
% 
% figure(20)
% imagesc(xs,zs,vm)
% title("V particle velocity")
% xlabel("lateral position (m)")
% ylabel("depth (m)")
% colorbar
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('Vzx_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(21)
% imagesc(xs,zs,vmw)
% title(sprintf("V particle velocity; %.0f dB",SNRdB))
% xlabel("lateral position (m)")
% ylabel("depth (m)")
% colorbar
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('Vzx_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% 
% %% Particle Velocity (spacetime and Kspace)
% fft_mdl = estimation_model.getSubmodel("model_FFT");
% fft_mdlw = estimation_modelw.getSubmodel("model_FFT");
% 
% figure(30)
% fft_mdl.visualize_spacetime()
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('Vspacetime_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(31)
% fft_mdlw.visualize_spacetime()
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('Vspacetime_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% 
% figure(32)
% fft_mdl.visualize_kspace(1)
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('Vkspace_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(33)
% fft_mdlw.visualize_kspace(1)
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('Vkspace_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% 
% %% Dispersion Curve
% dispersion_mdl = estimation_model.getSubmodel("model_DispersionCurve");
% dispersion_mdlw = estimation_modelw.getSubmodel("model_DispersionCurve");
% 
% figure(34)
% dispersion_mdl.visualize_dispersion_curve()
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('Cp_i%.0f_pure.png',i)), '-dpng', '-r300')
% end
% figure(35)
% dispersion_mdlw.visualize_dispersion_curve()
% if save_bool
%     print(gcf, fullfile(figure_folder,sprintf('Cp_i%.0f_wgnSNR%.0fdB.png',i,SNRdB)), '-dpng', '-r300')
% end
% 
% f_ls_temp = dispersion_mdlw.data_out.f_ls(dispersion_mdlw.data_out.c_mask)';

