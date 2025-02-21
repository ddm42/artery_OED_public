% Daniel Michael - ddm42
%
% Purpose: to make graphics for analysis of OED problem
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
load(fullfile(data_folder,problem_filename,"MayoDataOED_c_hat_15_10_31_20250318_213506.mat"))

%% Switch Optimization Criterion
% optcrtcase = 1;
% switch optcrtcase
%     case 1 % EBR
%         OptCrtHdl = @OptCrtEBR;
%         OptCrtStr = "EBR";
%         OptCrtClrbrLbl = "Empirical Bayes' Risk";
%         opt_crt_vec = OptCrtEBR(c_hat,c_p);
%         
%     case 2 % Variance
%         OptCrtHdl = @OptCrtVariance;
%         OptCrtStr = "Var";
%         OptCrtClrbrLbl = "Variance";
%         opt_crt_vec = OptCrtVariance(c_hat,c_p);
% end
% [~,k_min] = min(opt_crt_vec);

%% Define Expert Choice (EC) angles
EC1 = -4; % experts use -4, 0, 4°
EC2 = 0; % experts use -4, 0, 4°
EC3 = 4; % experts use -4, 0, 4°

l_EC(1) = find(angles==pi/180*EC1);
l_EC(2) = find(angles==pi/180*EC2);
l_EC(3) = find(angles==pi/180*EC3);
k_EC1 = find(prod(map_LtoK == [l_EC(1),l_EC(2)],2) | prod(map_LtoK == [l_EC(2),l_EC(1)],2));
k_EC2 = find(prod(map_LtoK == [l_EC(1),l_EC(3)],2) | prod(map_LtoK == [l_EC(3),l_EC(1)],2));
k_EC3 = find(prod(map_LtoK == [l_EC(3),l_EC(2)],2) | prod(map_LtoK == [l_EC(2),l_EC(3)],2));

%% Plot Optimality Criterion
figure(11)
N_Xi = size(map_LtoK,1);
N_theta = length(angles);
opt_crt_max = max(opt_crt_vec);
opt_crt_min = min(opt_crt_vec);
opt_crt_range = opt_crt_max-opt_crt_min;
opt_crt_img = (opt_crt_min-opt_crt_range/50)*ones(N_theta);
for k = 1:N_Xi
    l1 = map_LtoK(k,1);
    l2 = map_LtoK(k,2);
    opt_crt_img(l2,l1)=opt_crt_vec(k);
end
l1 = map_LtoK(k_min,1);
l2 = map_LtoK(k_min,2);
anglesDeg = angles*180/pi;
imagesc(anglesDeg,anglesDeg,opt_crt_img)
title(sprintf("Optimality Criterion: minimum at (%.2f,%.2f) degrees",anglesDeg(l1),anglesDeg(l2)))
cmap = parula(256);
cmap(1,:) = 0;
colormap(cmap)
clrbr = colorbar;
clrbr.Label.String = OptCrtClrbrLbl;
d_theta = anglesDeg(2)-anglesDeg(1);
rectangle('Position',[anglesDeg(l1)-.5*d_theta,anglesDeg(l2)-.5*d_theta,d_theta,d_theta],'EdgeColor','r')
xticks(anglesDeg)
yticks(anglesDeg)
xtickformat('%.1f')
ytickformat('%.1f')
xlabel('\theta_1 (degrees)')
ylabel('\theta_2 (degrees)')

%% Plot Optimal vs. Rest
figure(13)
% calculate error
E = c_hat-c_p; % error
SE = E.^2; % squared error
SSE_ijk = squeeze(sum(SE,1)); % sum of squared error
SSE_pk = reshape(SSE_ijk,[],N_Xi);
groupings = 4*ones(N_Xi,1);
groupings(k_min) = 0;
groupings(k_EC1) = 1;
groupings(k_EC2) = 2;
groupings(k_EC3) = 3;
boxplot(SSE_pk,groupings,Labels=[sprintf("\\xi^*:{%d,%d}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC1}:{%d,%d}°",EC1,EC2),sprintf("\\xi_{EC2}:{%d,%d}°",EC1,EC3),sprintf("\\xi_{EC3}:{%d,%d}°",EC2,EC3),"\xi_{other}"])
set(gca, 'TickLabelInterpreter', 'tex','FontSize',14);
ylabel('Error: $\|\hat{c} - c\|^2_2$',"Interpreter","latex","FontSize",20)
title("Parameter Comparison")

%% Plot Optimal vs. Rest (relative error)
% figure(14)
% % calculate error
% E = c_hat-c_p; % error
% rel_err_ijk = squeeze(vecnorm(E)./vecnorm(c_p));
% rel_err_pk = reshape(rel_err_ijk,[],N_Xi);
% groupings = 4*ones(N_Xi,1);
% groupings(k_min) = 0;
% groupings(k_EC1) = 1;
% groupings(k_EC2) = 2;
% groupings(k_EC3) = 3;
% boxplot(rel_err_pk,groupings,Labels=[sprintf("\\xi^*:{%d,%d}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC1}:{%d,%d}°",EC1,EC2),sprintf("\\xi_{EC2}:{%d,%d}°",EC1,EC3),sprintf("\\xi_{EC3}:{%d,%d}°",EC2,EC3),"\xi_{other}"])
% set(gca, 'TickLabelInterpreter', 'tex','FontSize',14);
% ylabel('Rel. Error: $\|\hat{c} - c\|_2 / \|c\|_2 $',"Interpreter","latex","FontSize",20)
% title("Optimal Experimental Parameters vs. The Rest")

%% Histogram for Optimal vs. EC3
figure(15)

% Extract SSE values for the two groups
SSE_opt = SSE_pk(:,groupings == 0);
SSE_EC = SSE_pk(:,groupings == 2);

% Plot histograms
h1 = histogram(SSE_opt);%, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h1.NumBins = 10;
hold on
h2 = histogram(SSE_EC);%, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h2.BinWidth = h1.BinWidth;

% Calculate means
mean_opt = mean(SSE_opt);
mean_EC = mean(SSE_EC);

% Add mean lines
xline(mean_opt, '--b', 'LineWidth', 1.5);
xline(mean_EC, '--r', 'LineWidth', 1.5);

% Labels and title
xlabel('Error: $\|\hat{c} - c\|^2_2$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Count', 'FontSize', 14);
title('\xi^* vs. \xi_{EC}', 'FontSize', 16);
legend({sprintf("\\xi^*:{%d,%d}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC}:{%d,%d}°",EC1,EC3),'mean_{opt}','mean_{EC}'}, 'Location', 'northeast');

hold off

%% Histogram for Optimal vs. EC3
figure(16)

% Calculate SSE difference
SSE_diff = SSE_opt-SSE_EC;

% Plot histograms
h_diff = histogram(SSE_diff);%, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
% h1.NumBins = 100;

% Labels and title
xlabel('Error Difference', 'Interpreter', 'latex', 'FontSize', 18);
ylabel('Count', 'FontSize', 16);
title('Error Difference (Optimal - EC)', 'FontSize', 16);

hold off











