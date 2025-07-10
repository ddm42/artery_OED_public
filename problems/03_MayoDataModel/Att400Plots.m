% Daniel Michael - ddm42
%
% Purpose: to plot shear wave attenuation, then make filters to sample good
% samples
clc; clear;

%% Variables
problem_filename = "MayoDataOED";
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
data_filename_Mayo = "Dataset_5pos_both_small_controls.mat";
MC_struct = load(fullfile(data_folder_Mayo,data_filename_Mayo));

% Postprocess Mayo Dataset
[metadata_T,dataset] = MayoData_postprocessing(MC_struct.dataset,MC_struct.profiles,MC_struct.elasVal,MC_struct.viscVal);
clear MC_struct

%%
f_ls = [100,200,300,400,500,600];

% calculate theoretical dispersion curve
w_ls = 2*pi*reshape(f_ls,[1 1 length(f_ls)]); % column vector
w_ls_sqd = w_ls.^2;
mu1 = 1000*(1:1:25); % (CONVERT kPa-->Pa)
mu2 = (0:0.5:10)'; % Pa-s
mu1_sqd = mu1.^2;
mu2_sqd = mu2.^2;
rho = 1000; % kg/m^3
c_p = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity

num = rho.*w_ls_sqd.*(sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd)-mu1);
dnm = 2*(mu1_sqd+w_ls_sqd.*mu2_sqd);
alpha = sqrt(num./dnm);

f = 400; % Hz
alpha_f = alpha(:,:,f_ls==f);

figure(1)
imagesc(mu1/1000,mu2,alpha_f/100)
ylabel("shear viscosity [Pa*s]")
xlabel("shear elasticity [kPa]")
set(gca,"YDir","normal")
title(sprintf("Attenuation @%.0fHz",f))
clrbr = colorbar;
clrbr.Label.String = 'Np/cm';
clrbr.Label.FontSize = 11;

% Make Grid of Points
[MU1, MU2] = meshgrid(mu1/1000, mu2);  
A = alpha_f / 100;   

figure(2);
scatter(MU1(:), MU2(:), 50, A(:), 'filled');    % 50 = marker size
xlabel("shear elasticity [kPa]");
ylabel("shear viscosity [Pa*s]");
title(sprintf("Attenuation @%.0f Hz", f));
colormap(jet);
clrbr = colorbar;
clrbr.Label.String = 'Np/cm';
clrbr.Label.FontSize = 11;
c_lims = clim;

% Filter Down
delx = 1; % [cm] distance that we measure amplitude ratio
R_thr = 0.15; % threshold ratio for c_mask from dispersion model
alpha_thresh = -log(R_thr)/delx; % Np/cm
A_mask = A<=alpha_thresh;

figure(3);
scatter(MU1(A_mask), MU2(A_mask), 50, A(A_mask), 'filled');    % 50 = marker size
xlabel("shear elasticity [kPa]");
ylabel("shear viscosity [Pa*s]");
title(sprintf("Filter: alpha(%.0fHz) <= %.1f Np/cm", f,alpha_thresh));
colormap(jet);
clrbr = colorbar;
clrbr.Label.String = 'Np/cm';
clrbr.Label.FontSize = 11;
caxis(c_lims);








