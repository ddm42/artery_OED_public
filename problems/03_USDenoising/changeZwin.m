%% Purpose: to add units and info to dataset struct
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
problem_filename = "03_USDenoising_GenerateNoisyDataset";
% filename = "03_USDenoising_GenerateNoisyDataset_combined_20250224_194741_organized.mat";
% load(fullfile(data_folder,problem_filename,filename));

%% Load Autocorrelation model
filename_atcr = "DEPRECATED\03_USDenoising_GenerateNoisyDataset_20250224_032023.mat";
load(fullfile(data_folder,problem_filename,filename_atcr));

%% Prepare Autocorrelation model
atcr_mdl = experiment_mdl.submodels{4};
data_in = data_out;















