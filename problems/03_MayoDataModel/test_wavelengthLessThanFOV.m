% Daniel Michael - ddm42
%
% Purpose: to make sure that the wavelength is less than the FOV width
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

%% Import Mayo Data
data_folder_Mayo = fullfile(data_folder,"ML_Data_2025","a");
data_folder_Mayo = string(data_folder_Mayo{1}(1:end-1));
data_filename_Mayo = "Dataset_5pos_both_small.mat";
load(strcat(data_folder_Mayo,data_filename_Mayo))

% Postprocess Mayo Dataset
[metadata_T,dataset] = MayoData_postprocessing(dataset,profiles,elasVal,viscVal);
clear elasVal viscVal profiles groups


%% Calculate wavelength
f_ls = 100:100:600;
N_f = length(f_ls);
w_ls = zeros(1,1,N_f);
w_ls(:) = 2*pi*f_ls; % column vector
w_ls_sqd = w_ls.^2;
mu1 = 1000*(unique(metadata_T.elasVal))'; % row vector (convert kPa-->Pa)
mu2 = (unique(metadata_T.viscVal)); % column vector
mu1_sqd = mu1.^2;
mu2_sqd = mu2.^2;
rho = 1000; % kg/m^3
c = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd)));

lambda = c./(w_ls./2./pi); % [mu1,mu2,omega]

lambda_min = min(lambda,[],"all"); % 1.7 mm
lambda_max = max(lambda,[],"all"); % 5 cm


% max(c,[],"all")
% min(c,[],"all")









