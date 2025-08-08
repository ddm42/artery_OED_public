% Daniel Michael - ddm42
%
% Purpose: to add variables to the matfileObj after postprocessRF
clc; clear;

%% Variables
problem_filename = "MayoDataOED";
N_scat = 1000;
k_downsample_desired = 3;
seed = 43;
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
% data_folder = "E:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

%% Import Mayo Data
data_folder_Mayo = fullfile(data_folder,"ML_Data_2025","a");
data_folder_Mayo = string(data_folder_Mayo{1}(1:end-1));
% data_folder_Mayo = "/data/MayoExperimentsData/ML_Data_2025/small_data";
data_filename_Mayo = "Dataset_5pos_both_small_controls.mat";
MC_struct = load(fullfile(data_folder_Mayo,data_filename_Mayo), 'dataset', 'profiles', 'elasVal', 'viscVal');

% Postprocess Mayo Dataset
[metadata_T,dataset] = MayoData_postprocessing(MC_struct.dataset, ...
    MC_struct.profiles,MC_struct.elasVal,MC_struct.viscVal);
clear MC_struct

%% Import MATFILE
data_filename = "MayoDataOED_RF_ijl_combined_data_1_80_31_20250813_131019.mat";
data_path = fullfile(data_folder,problem_filename,data_filename);
matfileObj = matfile(data_path,'Writable',true);

%% Organize Variables
[dataset_all,index_ls_all] = metadataToVDataset(metadata_T,dataset,matfileObj.metadata_T);

%% Add to MATFILE
matfileObj.dataset_all = dataset_all;
matfileObj.index_ls_all = index_ls_all;

