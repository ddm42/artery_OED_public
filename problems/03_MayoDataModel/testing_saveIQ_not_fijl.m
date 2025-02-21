% Purpose: to test that I could save only IQ data, and no information would
% be lost. The IQ demodulation operator is completely linearly. I found
% that it was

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
load(fullfile(data_folder,problem_filename,"MayoDataOED_ijk_10_15_21_20250304_102505.mat"))

%% Testing that I can save IQ data only
f1111 = f(:,:,1,1,1,1);
f1112 = f(:,:,1,1,1,2);
f12 = f1111+f1112;

data_in = experiment_mdl.data_out;
data_in.zs = experiment_mdl.submodels{2}.data_out.zs;
data_in.dz = experiment_mdl.submodels{2}.data_out.dz;

% IQ1
data_in.RF = f1111;
iqdemod_mdl = iqdemod_mdl.solve(data_in);
IQ1 = iqdemod_mdl.data_out.IQ;

% IQ2
data_in.RF = f1112;
iqdemod_mdl = iqdemod_mdl.solve(data_in);
IQ2 = iqdemod_mdl.data_out.IQ;

% IQ
data_in.RF = f12;
iqdemod_mdl = iqdemod_mdl.solve(data_in);
IQ = iqdemod_mdl.data_out.IQ;

% Error
err = norm(IQ-IQ1-IQ2,"fro")