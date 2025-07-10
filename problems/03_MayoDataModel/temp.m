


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
% data_folder_Mayo = "/data/MayoExperimentsData/ML_Data_2025/small_data";
data_filename_Mayo = "Dataset_5pos_both_small.mat";
s = load(fullfile(data_folder_Mayo,data_filename_Mayo));

% Postprocess Mayo Dataset
[metadata_T1,dataset1] = MayoData_postprocessing(s.dataset,s.profiles,s.elasVal,s.viscVal);
clear s


%% Import Data
data_filename = "MayoDataOED_RF_ijl_combined_data_15_10_31_20250311.mat";
data_path = fullfile(data_folder,problem_filename,data_filename);
matfileObj = matfile(data_path);
[~,~,~,N_mu,N_psi,N_theta] = size(matfileObj,'RF_all');
% experimental_modelA = matfileObj.experimental_modelA;
% data_out = experimental_modelA.data_out;
% angles_temp = matfileObj.angles;
dataset2 = matfileObj.dataset_all;
metadata_T2 = matfileObj.metadata_T_all;

%% Check if velocities match
i = 14;
dataset_temp2 = dataset2(:,:,i);
[dataset_temp1,rows] = metadataToVDataset(metadata_T1,dataset1,metadata_T2(i,:));

error = norm(dataset_temp1-dataset_temp2,'fro');



%% Figuring out awgn
y = ones(100,1);
figure(1)
plot(y)
hold on

% y2 = awgn(y,0.25,1,S);
% y2 = awgn(y,1+log10(2)*20,1,S);
% plot(y2)

y3 = awgn(y,1,'measured',42);
plot(y3)

y4 = awgn(y,1,'measured',42);
plot(y4)

legend
hold off


%%
meter = powermeter('ComputeCCDF',true);
meter(ones(100,1))

%%

rng(42);
% Add white noise
sig = ones(10,1)';
SNRdB = 5; % SNR=5dBW --> noise has 1/3 the power
signalpower = 'measured';
powertype = 'dB';
sigw = awgn(sig,SNRdB,signalpower,powertype);
sigw2 = awgn(sig,SNRdB,signalpower,powertype);


%%
xs = [0 1];
ts = [0 1];
SNRdB = 5; 
model_MayoDataWNoise(xs,ts)




