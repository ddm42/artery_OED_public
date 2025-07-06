% Daniel Michael - ddm42
%
% Purpose: to check if SNR increases by adding PWC angles, as predicted by
% the literature.
%
% Lessons Learned: The literature predicts that the SNR should increase at
% a rate of SNR=C*sqrt(N), where N is the number of PWC angles
% [Burckhardt_1978 p.3]. However, SNR in their case is the mean amplitude
% of the analytic signal divided by the standard deviation of the
% amplitude. This does not get to the heart of what we want to measure.
% Instead we want to measure "contrast" between echoic and anechoic
% regions? In this case, locations with point scatterers, and locations
% without them. However, because of the phase shift in the image caused by
% the emission signal, this might not be easily measured for point
% scatterers. 
%
% This analysis was done to explain why the greedy algorithm seemed to get
% worse after adding many angles. However, we might have stumbled upon the
% answer. There is high correlation (i.e. >0.8) between almost half the
% images. Images with high correlation should not increase the image
% contrast as much as expected by the theory. This makes sense intuitively,
% because adding the same image with itself should result in the same
% contrast ratio. 
%
% The SNR makes sense for images that are very similar. Both the mean and
% std should be increasing proportionally with N. The should result in a
% near constant SNR. That results in the somewhat random SNR plots.
%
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
% [~,~,~,N_mu,N_psi,N_theta] = size(matfileObj,'RF_all');
% experimental_modelA = matfileObj.experimental_modelA;
% data_out = experimental_modelA.data_out;
angles = matfileObj.angles;

%% Calculate SNR
RF = squeeze(matfileObj.RF_all(:,:,1,1,2,:));  % [Nx, Nz, Nk]
[Nz, Nx, Nk] = size(RF); % Nk=number of transmit angles

% Initialize
SNR_vals = zeros(1, Nk);
RF_sum = zeros(Nz-19, Nx);

% Loop to compute cumulative sum and SNR
DR=60;
for k = 1:Nk
    RF_sum = RF_sum + RF(20:end,:,k);
        % the scatterers only appear in the lower half of the image. so the
        % SNR reaches close to 1.91 (i.e. 5.62 dB) only when I reduce the field of view to
        % that portion.

    % Preprocess op0:
    RF_abs = abs(hilbert(RF_sum));  % get proper envelope
%     RF_abs = abs(RF_sum);  % get proper envelope

    signal(k) = mean(RF_abs(:));
    noise(k) = std(RF_abs(:));
    SNR_vals(k) = 20*log10(signal(k) / noise(k));
    ratio_vals(k) = signal(k) / noise(k);
end

% Plot
figure(1);
plot(1:Nk, signal, '-o');
xlabel('Number of Transmit Angles Combined');
ylabel('signal');
title('signal vs. Number of Transmit Angles Combined');
grid on;

% Plot
figure(2);
plot(1:Nk, noise, '-o');
xlabel('Number of Transmit Angles Combined');
ylabel('noise');
title('noise vs. Number of Transmit Angles Combined');
grid on;

% Plot
figure(3);
plot(1:Nk, SNR_vals, '-o');
xlabel('Number of Images Combined');
ylabel('SNR (dB)');
title('SNR vs. Number of Combined Images');
grid on;

%% Correlation Between angle images
% Compute pairwise correlations
corr_matrix = zeros(Nk, Nk);
for i = 1:Nk
    for j = i+1:Nk
        corr_matrix(i, j) = corr2(RF(20:end, :, i), RF(20:end, :, j));
        corr_matrix(j, i) = corr_matrix(i, j);
    end
    corr_matrix(i, i) = 1;
end

% Visualize correlation 
figure(4);
imagesc(-15:15,-15:15,corr_matrix);
colorbar;
xlabel('angleDeg');
ylabel('angleDeg');
title('Pairwise Correlation Across Angles');











