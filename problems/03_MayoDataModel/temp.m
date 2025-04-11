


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


%% Load Data
clearvars -except data_folder problem_filename
load(fullfile(data_folder,problem_filename,"MayoDataOED_RF_ijl_combined_data_15_10_31_20250311.mat"))
load(fullfile(data_folder,problem_filename,"MayoDataOED_c_hat_15_10_31_20250318_213506.mat"))

%%



% fs_zRF = imgen_mdl.data_out.c/2/imgen_mdl.data_out.dz;
% fs = fs_zRF;
% fd = iqdemod_mdl.data_out.fdemod;
% fc = min(fd,fs/4); %

xs_RF = experimental_modelA.submodels{1,2}.data_out.xs;
zs_RF = experimental_modelA.submodels{1,2}.data_out.zs;
f_x = 1/(xs_RF(2)-xs_RF(1));
f_z = 1/(zs_RF(2)-zs_RF(1));
dx_RF = xs_RF(2)-xs_RF(1);
dz_RF = zs_RF(2)-zs_RF(1);


%%
interp2([0 1],[0 1],[0 0; 0 0],[2 2]',[2 2]')








