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
% addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
% addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
% data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";
% figure_folder = "G:\My Drive\1_Work-Duke-Research\MilestoneExams\RPD\Figures\";

% % Macbook Air
addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
addpath("/Users/ddm42/gitRepos/FieldII/m_files/")
data_folder = '/Users/ddm42/Library/CloudStorage/GoogleDrive-defensedaniel@gmail.com/My Drive/1_Work-Duke-Research/Artery_Research/data/artery_OED/';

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
load(fullfile(data_folder,problem_filename,"MayoDataOED_phi_hist_greedy_2_12_31_20250723_091150.mat"))
load(fullfile(data_folder,problem_filename,"MayoDataOED_RF_ijl_combined_data_2_12_31_20250720_021635.mat"),'metadata_T')
parts = strsplit(data_folder, filesep);
new_parts = parts(1:end-4);
figure_folder = strcat(filesep,fullfile('',new_parts{:}, 'MilestoneExams','RPD','Figures',''));
optimal_params_deg = 180/pi*optimal_params;

%% Upload observations associated with top3 greedy-optimal angles
opt3_struct = load(fullfile(data_folder,problem_filename,"MayoDataOED_c_hat_2_12_31_20250723_141954.mat"), ...
    "lvec","c_hat_temp","c_p_temp","estimation_model");
l_opt = opt3_struct.lvec;
c_hat_opt = opt3_struct.c_hat_temp;
c_p_Comparison = opt3_struct.c_p_temp;
estimation_model = opt3_struct.estimation_model;

% Upload observations associated with expert-chosen (EC) angles
EC_struct = load(fullfile(data_folder,problem_filename,"MayoDataOED_c_hat_2_12_31_20250723_142715.mat"), ...
    "lvec","c_hat_temp","c_p_temp");
l_EC = EC_struct.lvec;
c_hat_EC = EC_struct.c_hat_temp;


%% Plot Optimality Criterion vs. N_a
figure(12)
plot(1:length(phi_hist),phi_hist,LineWidth=1.5)
set(gca, 'TickLabelInterpreter', 'tex','FontSize',16);
ylabel(sprintf("Optimality Criterion (%s)",OptCrtStr),"FontSize",20)
xlabel("number of PWC angles chosen","FontSize",20)
title(sprintf("Optimality Criterion (%s) vs. N_a (Greedy)",OptCrtStr),FontSize=20)
saveas(gcf,fullfile(figure_folder,'greedyEBR.png'))

%% Plot Optimal vs. Expert Chosen (EC)
figure(13)
% calculate error
E = c_hat_EC-c_p_Comparison; % error
SE = E.^2; % squared error
SSE_ij = squeeze(sum(SE,1,'omitmissing')); % sum of squared error
SSE_EC = reshape(SSE_ij,[],1);

E = c_hat_opt-c_p_Comparison; % error
SE = E.^2; % squared error
SSE_ij = squeeze(sum(SE,1,'omitmissing')); % sum of squared error
SSE_opt = reshape(SSE_ij,[],1);

SSE = [SSE_opt, SSE_EC];

angles_EC_deg = angles(l_EC)*180/pi;
angles_opt_deg = angles(l_opt)*180/pi;

boxplot(log(SSE),Labels=[sprintf("\\xi_{opt}:[%.0f,%.0f,%.0f]°",angles_opt_deg(1),angles_opt_deg(2),angles_opt_deg(3)),sprintf("\\xi_{EC}:[%.0f,%.0f,%.0f]°",angles_EC_deg(1),angles_EC_deg(2),angles_EC_deg(3))])
set(gca, 'TickLabelInterpreter', 'tex','FontSize',20);
ylabel('Log Error: log($\|\hat{c} - c\|^2_2$)',"Interpreter","latex","FontSize",26)
title("Parameter Comparison")
saveas(gcf,fullfile(figure_folder,'greedyLogError.png'))

%% Histogram for Optimal vs. EC
figure(15)

% Plot histograms
h1 = histogram(SSE_opt, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h1.NumBins = 10;
hold on
h2 = histogram(SSE_EC, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h2.BinWidth = h1.BinWidth;

% Calculate means
mean_opt = mean(SSE_opt);
mean_EC = mean(SSE_EC);

% Add mean lines
xline(mean_opt, '--b', 'LineWidth', 1.5);
xline(mean_EC, '--r', 'LineWidth', 1.5);

% Labels and title
set(gca, 'TickLabelInterpreter', 'tex','FontSize',16);
xlabel('Error: $\|\hat{c} - c\|^2_2$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);
title('\xi^* vs. \xi_{EC}', 'FontSize', 20);
legend({sprintf("\\xi^*:{%.0f,%.0f,%.0f}°",angles_opt_deg(1),angles_opt_deg(2),angles_opt_deg(3)),sprintf("\\xi_{EC}:{%.0f,%.0f,%.0f}°",angles_EC_deg(1),angles_EC_deg(2),angles_EC_deg(3)),'mean_{opt}','mean_{EC}'}, 'Location', 'northeast','FontSize',20);
saveas(gcf,fullfile(figure_folder,'greedyErrorHist.png'))

hold off

%% Histogram for Optimal vs. EC
figure(16)

% Calculate SSE difference
SSE_diff = SSE_opt-SSE_EC;

% Plot histograms
h_diff = histogram(SSE_diff, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
% h_diff.NumBins = 100;

% Labels and title
set(gca, 'TickLabelInterpreter', 'tex','FontSize',16);
xlabel('Error Difference', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);
title('Error Difference (Optimal - EC)', 'FontSize', 20);
saveas(gcf,fullfile(figure_folder,'greedyErrorDiffHist.png'))

hold off

% print frequency of improvement
percent_negative = 100 * mean(SSE_diff < 0);
fprintf('Percentage of negative values: %.2f%%\n', percent_negative);

%% Make plot of best and worst improvement
[N_f,N_mu,N_psi] = size(c_hat_opt);

% Find best/worst case scenario
[diff_best,p_best] = min(SSE_diff);
[diff_worst,p_worst] = max(SSE_diff);
[i_best,j_best] = ind2sub([N_mu,N_psi],p_best);
[i_worst,j_worst] = ind2sub([N_mu,N_psi],p_worst);
c_opt_best = c_hat_opt(:,i_best,j_best);
c_EC_best = c_hat_EC(:,i_best,j_best);
c_opt_worst = c_hat_opt(:,i_worst,j_worst);
c_EC_worst = c_hat_EC(:,i_worst,j_worst);

% % Extract true dispersion curve
c_p_best = c_p(:,i_best);
c_p_worst = c_p(:,i_worst);

% extract f_ls
f_ls = estimation_model.submodels{1,4}.data_out.f_ls;
f_range = [100,400]; % [min,max] Hz
f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);
f_ls = f_ls(f_ls_idx);

% extract material properties
mu1_best = metadata_T.elasVal(i_best);
mu2_best = metadata_T.viscVal(i_best);
mu1_worst = metadata_T.elasVal(i_worst);
mu2_worst = metadata_T.viscVal(i_worst);

% make "best" plot
figure(20)
plot(f_ls,c_opt_best,'b','DisplayName','opt','LineWidth',1)
set(gca, 'TickLabelInterpreter', 'tex','FontSize',18);
hold on
plot(f_ls,c_EC_best,'r','DisplayName','EC','LineWidth',1)
plot(f_ls,c_p_best,'--k','DisplayName','true','LineWidth',1)
xlabel("frequency (Hz)",'FontSize',20)
ylabel("phase velocity (m/s)",'FontSize',20)
legend('Location','northwest','FontSize',20)
title(sprintf("Best Case: Error Diff = %.0f\nmu1=%.0f [kPa]; mu2=%.1f [Pa-s]", ...
    diff_best,mu1_best,mu2_best),'FontSize',20)
hold off
saveas(gcf,fullfile(figure_folder,'greedyBestCase.png'))

% make "worst" plot
figure(21)
plot(f_ls,c_opt_worst,'b','DisplayName','opt','LineWidth',1)
set(gca, 'TickLabelInterpreter', 'tex','FontSize',18);
hold on
plot(f_ls,c_EC_worst,'r','DisplayName','EC','LineWidth',1)
plot(f_ls,c_p_worst,'--k','DisplayName','true','LineWidth',1)
xlabel("frequency (Hz)",'FontSize',20)
ylabel("phase velocity (m/s)",'FontSize',20)
legend('Location','northwest','FontSize',20)
title(sprintf("Worst Case: Error Diff = %.0f\nmu1=%.0f [kPa]; mu2=%.1f [Pa-s]", ...
    diff_worst,mu1_worst,mu2_worst),'FontSize',20)
hold off
saveas(gcf,fullfile(figure_folder,'greedyWorstCase.png'))




% %% Histogram for opt3 vs. opt5
% 
% % Load Comparison data
% load(fullfile(data_folder,problem_filename,"MayoDataOED_c_hat_15_10_31_20250706_165351.mat"),"lvec","c_hat_temp","c_p_temp","estimation_model","angles_temp")
% c_hat_opt5 = c_hat_temp;
% l_opt5 = lvec;
% 
% E = c_hat_opt5-c_p_temp; % error
% SE = E.^2; % squared error
% SSE_ij = squeeze(sum(SE,1)); % sum of squared error
% SSE_opt5 = reshape(SSE_ij,[],1);
% 
% SSE = [SSE_opt, SSE_opt5];
% 
% angles_opt_deg = angles(l_opt)*180/pi;
% angles_opt5_deg = angles(l_opt5)*180/pi;
% 
% figure(17)
% 
% % Plot histograms
% h1 = histogram(SSE_opt5);%, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
% h1.NumBins = 10;
% hold on
% h2 = histogram(SSE_opt);%, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
% h2.BinWidth = h1.BinWidth;
% 
% % Calculate means
% mean_opt5 = mean(SSE_opt5);
% mean_opt = mean(SSE_opt);
% 
% 
% % Add mean lines
% xline(mean_opt5, '--b', 'LineWidth', 1.5);
% xline(mean_opt, '--r', 'LineWidth', 1.5);
% 
% % Labels and title
% xlabel('Error: $\|\hat{c} - c\|^2_2$', 'Interpreter', 'latex', 'FontSize', 20);
% ylabel('Count', 'FontSize', 14);
% title('\xi^*_3 vs. \xi^*_5', 'FontSize', 16);
% legend({sprintf("\\xi^*:{%.0f,%.0f,%.0f,%.0f,%.0f}°",angles_opt5_deg(1),angles_opt5_deg(2),angles_opt5_deg(3),angles_opt5_deg(4),angles_opt5_deg(5)),sprintf("\\xi^*:{%.0f,%.0f,%.0f}°",angles_opt_deg(1),angles_opt_deg(2),angles_opt_deg(3)),'mean_{opt5}','mean_{opt3}'}, 'Location', 'northeast');
% 
% hold off
% 
% %% Histogram for Optimal vs. EC3
% figure(18)
% 
% % Calculate SSE difference
% SSE_diff = SSE_opt5-SSE_opt;
% 
% % Plot histograms
% h_diff = histogram(SSE_diff);%, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
% % h1.NumBins = 100;
% 
% % Labels and title
% xlabel('Error Difference', 'Interpreter', 'latex', 'FontSize', 18);
% ylabel('Count', 'FontSize', 16);
% title('Error Difference (Optimal5 - Optimal3)', 'FontSize', 16);
% 
% hold off




