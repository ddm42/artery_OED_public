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
load(fullfile(data_folder,problem_filename,"MayoDataOED_phi_hist_greedy_15_10_31_20250319_110754.mat"))

%% Plot Optimality Criterion vs. N_a
figure(12)
plot(1:length(phi_hist),phi_hist,LineWidth=1.5)
ylabel(sprintf("Optimality Criterion"),"FontSize",20)
xlabel("number of PWC angles chosen","FontSize",20)
title(sprintf("Optimality Criterion vs. N_{angles}"),'FontSize', 22)
f = gcf;
hAx=gca;                    % create an axes
hAx.LineWidth=1; 
exportgraphics(f,'OptCrt_Nangles.png','Resolution',300)

%% Plot Optimal vs. Expert Chosen (EC)
% Load Comparison data
load(fullfile(data_folder,problem_filename,"MayoDataOED_Compare_c_hats_15_10_31_20250319_123443.mat"),"l_EC","l_opt","c_hat_EC","c_hat_opt","c_p_Comparison","angles_Comparison")




figure(13)
% calculate error
E = c_hat_EC-c_p_Comparison; % error
SE = E.^2; % squared error
SSE_ij = squeeze(sum(SE,1)); % sum of squared error
SSE_EC = reshape(SSE_ij,[],1);

E = c_hat_opt-c_p_Comparison; % error
SE = E.^2; % squared error
SSE_ij = squeeze(sum(SE,1)); % sum of squared error
SSE_opt = reshape(SSE_ij,[],1);

SSE = [SSE_opt, SSE_EC];

angles_EC_deg = angles(l_EC)*180/pi;
angles_opt_deg = angles(l_opt)*180/pi;

bh = boxplot(log(SSE),Labels=[sprintf("\\xi_{opt}:[%d,%d,%d]°",angles_opt_deg(1),angles_opt_deg(2),angles_opt_deg(3)),sprintf("\\xi_{EC}:[%d,%d,%d]°",angles_EC_deg(1),angles_EC_deg(2),angles_EC_deg(3))]);
set(gca, 'TickLabelInterpreter', 'tex','FontSize',18);
ylabel('Log Error: $\log(\|\hat{c} - c\|^2_2)$',"Interpreter","latex","FontSize",20)
title("Parameter Comparison",'FontSize', 22)
% ylim([-0.2 4.37])
set(bh,'LineWidth', 2);

hAx=gca;                    % create an axes
hAx.LineWidth=1;  

% text('String', 'excluding outliers', 'Units', 'normalized', ...
%      'Position', [0.05, 1], 'VerticalAlignment', 'top', ...
%      'HorizontalAlignment', 'left', 'Color', 'r','FontSize',20);

f = gcf;
exportgraphics(f,'BoxPlot.png','Resolution',600)


%% Histogram for Optimal vs. EC
figure(15)

% Calculate denominator for each relative error
SSE_c_p_i = reshape(sum((c_p_Comparison.^2),1),[],1);

% calculate error
E = c_hat_EC-c_p_Comparison; % error
SE = E.^2; % squared error
SSE_ij = squeeze(sum(SE,1)); % sum of squared error
rSSE_ij = SSE_ij./SSE_c_p_i;
rSSE_EC = reshape(rSSE_ij,[],1);

E = c_hat_opt-c_p_Comparison; % error
SE = E.^2; % squared error
SSE_ij = squeeze(sum(SE,1)); % sum of squared error
rSSE_ij = SSE_ij./SSE_c_p_i;
rSSE_opt = reshape(rSSE_ij,[],1);

% Plot histograms
h1 = histogram(rSSE_opt, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h1.NumBins = 10;
hold on
h2 = histogram(rSSE_EC, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h2.BinWidth = h1.BinWidth;

% Calculate means
mean_opt = mean(rSSE_opt);
mean_EC = mean(rSSE_EC);

% Add mean lines
xline(mean_opt, '--b', 'LineWidth', 1.5);
xline(mean_EC, '--r', 'LineWidth', 1.5);

% Labels and title
xlabel('Rel. Error: $\|\hat{c} - c\|^2_2/\|c\|^2_2$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability',"FontSize",20);
title('\xi_{opt} vs. \xi_{expert}', 'FontSize', 22);
legend({sprintf("\\xi_{opt}:{%d,%d,%d}°",angles_opt_deg(1),angles_opt_deg(2),angles_opt_deg(3)),sprintf("\\xi_{EC}:{%d,%d,%d}°",angles_EC_deg(1),angles_EC_deg(2),angles_EC_deg(3)),'mean_{opt}','mean_{EC}'}, 'Location', 'northeast','FontSize',16);

hAx=gca;                    % create an axes
hAx.LineWidth=1;  

f = gcf;
exportgraphics(f,'ErrHist.png','Resolution',600)

hold off

%% Histogram for Optimal vs. EC
figure(16)

% Calculate SSE difference
SSE_diff = rSSE_opt-rSSE_EC;

% Plot histograms
h_diff = histogram(SSE_diff, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
% h_diff.NumBins = 100;

% Labels and title
xlabel('Relative Error Difference', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability',"FontSize",20);
title('Error Difference (Optimal - Expert)', 'FontSize', 22);

hAx=gca;                    % create an axes
hAx.LineWidth=1;  

f = gcf;
exportgraphics(f,'ErrDiff.png','Resolution',600)

hold off






%% Histogram for opt3 vs. opt5

% Load Comparison data
load(fullfile(data_folder,problem_filename,"MayoDataOED_c_hat_15_10_31_20250320_113601.mat"),"lvec","c_hat_temp","c_p_temp","estimation_model","angles_temp")
c_hat_opt5 = c_hat_temp;
l_opt5 = lvec;

E = c_hat_opt5-c_p_temp; % error
SE = E.^2; % squared error
SSE_ij = squeeze(sum(SE,1)); % sum of squared error
rSSE_ij = SSE_ij./SSE_c_p_i;
rSSE_opt5 = reshape(rSSE_ij,[],1);

rSSE = [rSSE_opt, rSSE_opt5];

angles_opt_deg = angles(l_opt)*180/pi;
angles_opt5_deg = angles(l_opt5)*180/pi;

figure(17)

% Plot histograms
h1 = histogram(rSSE_opt5, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h1.NumBins = 10;
hold on
h2 = histogram(rSSE_opt, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h2.BinWidth = h1.BinWidth;

% Calculate means
mean_opt5 = mean(rSSE_opt5);
mean_opt = mean(rSSE_opt);


% Add mean lines
xline(mean_opt5, '--b', 'LineWidth', 1.5);
xline(mean_opt, '--r', 'LineWidth', 1.5);

% Labels and title
xlabel('Error: $\|\hat{c} - c\|^2_2$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability',"FontSize",20);
title('\xi^*_3 vs. \xi^*_5', 'FontSize', 22);
legend({sprintf("\\xi^*:{%d,%d,%d,%.0f,%.0f}°",angles_opt5_deg(1),angles_opt5_deg(2),angles_opt5_deg(3),angles_opt5_deg(4),angles_opt5_deg(5)),sprintf("\\xi^*:{%d,%d,%d}°",angles_opt_deg(1),angles_opt_deg(2),angles_opt_deg(3)),'mean_{opt5}','mean_{opt3}'}, 'Location', 'northeast');

hold off

%% Histogram for Optimal vs. EC3
figure(18)

% Calculate SSE difference
SSE_diff = rSSE_opt5-rSSE_opt;

% Plot histograms
h_diff = histogram(SSE_diff, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
% h1.NumBins = 100;

% Labels and title
xlabel('Error Difference', 'Interpreter', 'latex', 'FontSize', 18);
ylabel('Probability',"FontSize",20);
title('Error Difference (Optimal5 - Optimal3)', 'FontSize', 16);

hold off






