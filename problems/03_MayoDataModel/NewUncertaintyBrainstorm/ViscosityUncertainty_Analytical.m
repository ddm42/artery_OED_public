% Daniel Michael - ddm42
%
% Purpose: to study change in dispersion curve due to viscosity uncertainty
%   phase velocity computed using analytical equation
clc; clear;

%% Variables
problem_filename = "MayoDataOED";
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
% data_folder = 'U:\ddm42\artery_OED\';

%% make directory
figure_folder = fullfile(data_folder,problem_filename,"Figures","ViscosityUncertainty_Analytical");
[status,msg,msgID] = mkdir(figure_folder);
if ~status
    fprintf("%s\n",msg)
    fprintf(msgID)
end

%% compute
f_ls = linspace(100,600,200); % Hz

% calculate theoretical dispersion curve
w_ls = 2*pi*reshape(f_ls,[1 1 length(f_ls)]); % column vector
w_ls_sqd = w_ls.^2;
mu1 = 1000*(1:1:25)'; % (CONVERT kPa-->Pa)
mu2 = (0:0.5:10); % Pa-s
mu1_sqd = mu1.^2;
mu2_sqd = mu2.^2;
rho = 1000; % kg/m^3
c_p = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity

num = rho.*w_ls_sqd.*(sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd)-mu1);
dnm = 2*(mu1_sqd+w_ls_sqd.*mu2_sqd);
alpha = sqrt(num./dnm);


%% make plots
MU1 = 12; % kPa
MU1 = 1000*MU1; % (CONVERT kPa-->Pa)

mask_mu = (mu1 == MU1);
cp_slice = squeeze(c_p(mask_mu, :, :));  % dimensions: [num_mu2, length(f_ls)]

figure(1); 
for k = 1:length(mu2)
    plot(f_ls, cp_slice(k, :), 'DisplayName', ['\mu_2 = ' num2str(mu2(k))]);
    if k==1
        hold on
    end
end
xlabel('Frequency (Hz)');
ylabel('Phase Velocity c_p (m/s)');
title(['Dispersion for \mu_1 = ' num2str(MU1/1000) ' kPa']);
legend('show');
grid on;
hold off;

%% make plots
MU2 = 10; % Pa-s

mask_mu = (mu2 == MU2);
cp_slice = squeeze(c_p(:, mask_mu, :));  % dimensions: [num_mu2, length(f_ls)]

figure(1); 
for k = 1:length(mu1)
    plot(f_ls, cp_slice(k, :), 'DisplayName', ['\mu_1 = ' num2str(mu1(k)/1000)]);
    if k==1
        hold on
    end
end
xlabel('Frequency (Hz)');
ylabel('Phase Velocity c_p (m/s)');
title(['Dispersion for \mu_2 = ' num2str(MU2) ' Pa-s']);
legend('show');
grid on;
hold off;


%% Grid of MU1 plots

MU1v = [1,5,10,15,20,25];
MU1v = MU1v*1000;

figure(1)
tiledlayout(2, 3);  % Define rows x columns based on length(MU1v)
font_size = 16;
for i = 1:length(MU1v)
    nexttile;
    MU1 = MU1v(i);          % scalar Pa value
    mask = (mu1 == MU1);
    cp_slice = squeeze(c_p(mask, :, :));
    for k = 1:length(mu2)
        plot(f_ls, cp_slice(k, :));
        hold on;
    end
    hold off;
    xlabel('Frequency (Hz)','FontSize',font_size);
    ylabel('Phase Velocity c_p (m/s)','FontSize',font_size);
    title(['\mu_1 = ' num2str(MU1/1000) ' kPa'],'FontSize',font_size+2);
end
sgtitle("Viscosity Sensitivity",'FontSize',font_size+2)
if save_bool
    print(gcf, fullfile(figure_folder,'MU1_grid.png'), '-dpng', '-r300')
end


%% Grid of MU2 plots

MU2v = [0,2,4,6,8,10];
font_size = 16;
figure(1)
tiledlayout(2, 3);  % Define rows x columns based on length(MU1v)

for i = 1:length(MU2v)
    nexttile;
    MU2 = MU2v(i);          % scalar Pa value
    mask = (mu2 == MU2);
    cp_slice = squeeze(c_p(:, mask, :));
    for k = 1:length(mu1)
        plot(f_ls, cp_slice(k, :));
        hold on;
    end
    hold off;
    xlabel('Frequency (Hz)','FontSize',font_size);
    ylabel('Phase Velocity c_p (m/s)','FontSize',font_size);
    title(['\mu_2 = ' num2str(MU2) ' Pa-s'],'FontSize',font_size);
end
sgtitle("Elasticity Sensitivity",'FontSize',font_size+2)
if save_bool
    print(gcf, fullfile(figure_folder,'MU2_grid.png'), '-dpng', '-r300')
end






