%% Purpose: to plot Bmode images from generated dataset
clear; clc;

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

%% Load Data
filename = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\03_USDenoising_GenerateNoisyDataset\03_USDenoising_GenerateNoisyDataset_combined_20250301_organized";
load(filename);

%% Extract Variables
IQ = dataset.IQ_observed.value;
xs = dataset.xs.value;
zs = dataset.zs.value;
Nz = size(IQ,1);
dz = zs(2)-zs(1);
zs = zs(1):dz:(zs(1)+(Nz-1)*dz);


%% Initalize model IQ 
model_iq = model_IQdemod(1);
model_iq.data_out.zs = zs;
log_scale_bool = 1;
delay = 0;
ts = 0;

%% Plot samples
N_samples = 10;
for i = 1:N_samples
    figure
    model_iq.data_out.IQ = IQ(:,:,1,i);
    model_iq.visualize_images(xs,ts,delay,log_scale_bool);
    title(sprintf("compressed (log-scale) B-mode: Sample %d",i))
end





















