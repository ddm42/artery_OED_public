% Daniel Michael - ddm42
%
% Purpose: to make graphics for analysis of OED problem
clc; clear;

%% Variables
problem_filename = "MayoDataOED";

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
load(fullfile(data_folder,problem_filename,"MayoDataOED_c_hat_global_1_1_31_20250806_180738.mat"))
load(fullfile(data_folder,problem_filename,"MayoDataOED_RF_ijl_combined_data_1_1_31_20250806_152055.mat"),'metadata_T','experimental_modelA','dataset_all')
figure_folder = strcat(extractBefore(data_folder,'Artery_Research'),filesep,fullfile('MilestoneExams','RPD','Figures',''));
save_bool = true;

% filtering frequency range
f_ls_temp = estimation_model.submodels{1,4}.data_out.f_ls;
f_ls_100_600 = f_ls_temp(f_ls_temp >= 100 & f_ls_temp <= 600);
f_range = [100,400]; % [min,max] Hz
f_range_mask = f_ls_100_600 >= f_range(1) & f_ls_100_600 <= f_range(2);
f_ls = f_ls_100_600(f_range_mask);
c_hat = c_hat(f_range_mask,:,:,:);
c_p = c_p(f_range_mask,:);

%% Compute ground truth dispersion curve
% % create supermodel
% experimental_modelB = experimental_modelA;
% [~,mech_idx] = experimental_modelB.getSubmodel("model_MayoData");
% experimental_modelB.submodels{mech_idx}.SNRdB = Inf; % no noise
% supermodel = model_SuperModel([estimation_model.submodels,experimental_modelB.submodels]);
% 
% % initialize variables
% [N_f,N_mu] = size(c_p);
% c_p = zeros(N_f,N_mu);
% 
% % compute dispersion curves
% for p = 1:N_mu
%     dataset_i = metadataToVDataset(metadata_T,dataset_all,metadata_T(p,:));
%     c_p(:,p) = getTheoreticalDispersion(supermodel,dataset_i,f_range);
% end

%% Switch Optimization Criterion
% optcrtcase = 1;
% switch optcrtcase
%     case 1 % EBR
%         OptCrtHdl = @OptCrtEBR;
%         OptCrtStr = "EBR";
%         OptCrtClrbrLbl = "Empirical Bayes' Risk";
%         opt_crt_vec = OptCrtEBR(c_hat,c_p);
%     case 2 % Variance
%         OptCrtHdl = @OptCrtVariance;
%         OptCrtStr = "Var";
%         OptCrtClrbrLbl = "Variance";
%         opt_crt_vec = OptCrtVariance(c_hat,c_p);
%     case 3 % relative EBR
%         OptCrtHdl = @OptCrtRelEBR;
%         OptCrtStr = "rEBR";
%         OptCrtClrbrLbl = "Relative Empirical Bayes' Risk";
%         opt_crt_vec = OptCrtRelEBR(c_hat,c_p);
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
title(sprintf("Optimality Criterion: minimum at (%.0f,%.0f) degrees",anglesDeg(l1),anglesDeg(l2)),FontSize=14)
% clim([(opt_crt_min-opt_crt_range/50) 100])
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
if save_bool
    saveas(gcf,fullfile(figure_folder,sprintf('global%s.png',OptCrtStr)))
end

%% Plot Optimal vs. Rest
figure(12)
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
boxplot(SSE_pk,groupings,Labels=[sprintf("\\xi^*:{%.0f,%.0f}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC1}:{%.0f,%.0f}°",EC1,EC2),sprintf("\\xi_{EC2}:{%.0f,%.0f}°",EC1,EC3),sprintf("\\xi_{EC3}:{%.0f,%.0f}°",EC2,EC3),"\xi_{other}"])
set(gca, 'TickLabelInterpreter', 'tex','FontSize',14);
ylabel('Squared Error: log($\|\hat{c} - c\|^2_2$)',"Interpreter","latex","FontSize",20)
title("Parameter Comparison")
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalError.png'))
end 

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
boxplot(log(SSE_pk),groupings,Labels=[sprintf("\\xi^*:{%.0f,%.0f}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC1}:{%.0f,%.0f}°",EC1,EC2),sprintf("\\xi_{EC2}:{%.0f,%.0f}°",EC1,EC3),sprintf("\\xi_{EC3}:{%.0f,%.0f}°",EC2,EC3),"\xi_{other}"])
set(gca, 'TickLabelInterpreter', 'tex','FontSize',14);
ylabel('Log SE: log($\|\hat{c} - c\|^2_2$)',"Interpreter","latex","FontSize",20)
title("Parameter Comparison")
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalLogError.png'))
end 

%% Plot Optimal vs. Rest (relative error)
figure(14)
% calculate error
E = c_hat-c_p; % error
SE = E.^2; % squared error
SSE_ijk = squeeze(sum(SE,1)); % sum of squared error
Sc = c_p.^2;
SSc_i = sum(Sc,1)';
rSSE_ijk = SSE_ijk./SSc_i;
rSSE_pk = reshape(rSSE_ijk,[],N_Xi);
groupings = 4*ones(N_Xi,1);
groupings(k_min) = 0;
groupings(k_EC1) = 1;
groupings(k_EC2) = 2;
groupings(k_EC3) = 3;
boxplot(log(rSSE_pk),groupings,Labels=[sprintf("\\xi^*:{%.0f,%.0f}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC1}:{%.0f,%.0f}°",EC1,EC2),sprintf("\\xi_{EC2}:{%.0f,%.0f}°",EC1,EC3),sprintf("\\xi_{EC3}:{%.0f,%.0f}°",EC2,EC3),"\xi_{other}"])
set(gca, 'TickLabelInterpreter', 'tex','FontSize',14);
ylabel('Log RSE: log($\|\hat{c} - c\|^2_2 / \|c\|^2_2$)',"Interpreter","latex","FontSize",20)
title("Parameter Comparison")
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalLogRelError.png'))
end 

%% specify best EC pair
medians = [median(log(SSE_pk(k_EC1))), median(log(SSE_pk(k_EC2))), median(log(SSE_pk(k_EC3)))];
[~, best_EC_pair] = min(medians);

k_EC = [k_EC1,k_EC2,k_EC3];
k_EC = k_EC(best_EC_pair);
ls_EC = map_LtoK(k_EC,:);
anglesDeg_EC = anglesDeg(ls_EC);

%% Histogram for Optimal vs. EC3
figure(15)

% Extract SSE values for the two groups
SSE_opt = SSE_pk(:,groupings == 0);
SSE_EC = SSE_pk(:,groupings == best_EC_pair);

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
xlabel('Squared Error: $\|\hat{c} - c\|^2_2$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);
title('\xi^* vs. \xi_{EC}', 'FontSize', 20);
legend({sprintf("\\xi^*:{%.0f,%.0f}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC}:{%.0f,%.0f}°",anglesDeg_EC(1),anglesDeg_EC(2)),'mean_{opt}','mean_{EC}'}, 'Location', 'northeast','FontSize',16);
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalErrorHist.png'))
end
hold off

%% Histogram for Optimal vs. EC3
figure(16)

% Extract SSE values for the two groups
rSSE_opt = rSSE_pk(:,groupings == 0);
rSSE_EC = rSSE_pk(:,groupings == best_EC_pair);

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
set(gca, 'TickLabelInterpreter', 'tex','FontSize',16);
xlabel('Relative Squared Error: $\|\hat{c} - c\|^2_2 / \|c\|^2_2$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);
title('\xi^* vs. \xi_{EC}', 'FontSize', 20);
legend({sprintf("\\xi^*:{%.0f,%.0f}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC}:{%.0f,%.0f}°",anglesDeg_EC(1),anglesDeg_EC(2)),'mean_{opt}','mean_{EC}'}, 'Location', 'northeast','FontSize',16);
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalRelErrorHist.png'))
end
hold off

%% Histogram for Optimal vs. EC3
figure(17)

% Extract SSE values for the two groups
SSE_opt = SSE_pk(:,groupings == 0);
SSE_EC = SSE_pk(:,groupings == best_EC_pair);

% Plot histograms
h1 = histogram(log(SSE_opt), 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h1.NumBins = 10;
hold on
h2 = histogram(log(SSE_EC), 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h2.BinWidth = h1.BinWidth;

% Calculate means
mean_opt = mean(SSE_opt);
mean_EC = mean(SSE_EC);

% Add mean lines
xline(log(mean_opt), '--b', 'LineWidth', 1.5);
xline(log(mean_EC), '--r', 'LineWidth', 1.5);

% Labels and title
set(gca, 'TickLabelInterpreter', 'tex','FontSize',16);
xlabel('Log-SE: log($\|\hat{c} - c\|^2_2$)', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);
title('\xi^* vs. \xi_{EC}', 'FontSize', 20);
legend({sprintf("\\xi^*:{%.0f,%.0f}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC}:{%.0f,%.0f}°",anglesDeg_EC(1),anglesDeg_EC(2)),'mean_{opt}','mean_{EC}'}, 'Location', 'northeast','FontSize',16);
xlim([-3 15])
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalLogSEHist.png'))
end
hold off

%% Histogram for Optimal vs. EC3
figure(18)

% Extract SSE values for the two groups
rSSE_opt = rSSE_pk(:,groupings == 0);
rSSE_EC = rSSE_pk(:,groupings == best_EC_pair);

% Plot histograms
h1 = histogram(log(rSSE_opt), 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h1.NumBins = 10;
hold on
h2 = histogram(log(rSSE_EC), 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
h2.BinWidth = h1.BinWidth;

% Calculate means
mean_opt = mean(rSSE_opt);
mean_EC = mean(rSSE_EC);

% Add mean lines
xline(log(mean_opt), '--b', 'LineWidth', 1.5);
xline(log(mean_EC), '--r', 'LineWidth', 1.5);

% Labels and title
set(gca, 'TickLabelInterpreter', 'tex','FontSize',16);
xlabel('Log-RSE: log($\|\hat{c} - c\|^2_2 / \|c\|^2_2$)', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);
title('\xi^* vs. \xi_{EC}', 'FontSize', 20);
legend({sprintf("\\xi^*:{%.0f,%.0f}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC}:{%.0f,%.0f}°",anglesDeg_EC(1),anglesDeg_EC(2)),'mean_{opt}','mean_{EC}'}, 'Location', 'northeast','FontSize',16);
xlim([-6 3])
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalLogRSEHist.png'))
end
hold off

%% Histogram for Optimal vs. EC3
figure(19)

% Calculate SSE difference
SSE_diff = SSE_opt-SSE_EC;

% Plot histograms
h_diff = histogram(SSE_diff, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
% h_diff.NumBins = 9;

% Labels and title
xlabel('Squared Error Difference', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);
title('Error Difference (Optimal - EC)', 'FontSize', 16);
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalErrorDiffHist.png'))
end
hold off
% print frequency of improvement
percent_negative = 100 * mean(SSE_diff < 0);
fprintf('Percentage of negative values: %.2f%%\n', percent_negative);

%% Histogram for Optimal vs. EC3
figure(20)

% Calculate SSE difference
rSSE_diff = rSSE_opt-rSSE_EC;

% Plot histograms
h_diff = histogram(100*rSSE_diff, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
% h1.NumBins = 100;

% Labels and title
xlabel('Relative Squared Error Difference (\%)', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);
title('Rel. Error Difference (Optimal - EC)', 'FontSize', 16);
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalRelErrorDiffHist.png'))
end
hold off

%% Make plot of best and worst improvement
k_ECs = [k_EC1,k_EC2,k_EC3];
k_EC = k_ECs(best_EC_pair);
% k_opt = k_min;
[N_f,N_mu,N_psi,N_xi] = size(c_hat);
c_hat_reshaped = reshape(c_hat,N_f,N_mu*N_psi,N_xi);

% Find best/worst case scenario
[diff_best,p_best] = min(SSE_diff);
c_opt_best = c_hat_reshaped(:,p_best,k_min);
c_EC_best = c_hat_reshaped(:,p_best,k_EC);

[diff_worst,p_worst] = max(SSE_diff);
c_opt_worst = c_hat_reshaped(:,p_worst,k_min);
c_EC_worst = c_hat_reshaped(:,p_worst,k_EC);

% Extract true dispersion curve
[i_best,j_best] = ind2sub([N_mu,N_psi],p_best);
[i_worst,j_worst] = ind2sub([N_mu,N_psi],p_worst);
c_p_best = c_p(:,i_best);
c_p_worst = c_p(:,i_worst);

% extract f_ls
f_ls = estimation_model.submodels{1,4}.data_out.f_ls;
% f_range = [100,600]; % [min,max] Hz
f_range_mask = f_ls >= f_range(1) & f_ls <= f_range(2);
f_ls = f_ls(f_range_mask);

% extract material properties
mu1_best = metadata_T.elasVal(i_best);
mu2_best = metadata_T.viscVal(i_best);
mu1_worst = metadata_T.elasVal(i_worst);
mu2_worst = metadata_T.viscVal(i_worst);

% make "best" plot
figure(25)
plot(f_ls,c_opt_best,'DisplayName','opt')
set(gca, 'TickLabelInterpreter', 'tex','FontSize',18);
hold on
plot(f_ls,c_EC_best,'DisplayName','EC')
plot(f_ls,c_p_best,'DisplayName','true')
xlabel("frequency (Hz)",'FontSize',20)
ylabel("phase velocity (m/s)",'FontSize',20)
legend('Location','northwest','FontSize',20)
title(sprintf("Best Case: Error Diff = %.0f\nmu1=%.0f [kPa]; mu2=%.1f [Pa-s]", ...
    diff_best,mu1_best,mu2_best),'FontSize',20)
hold off
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalBestCase.png'))
end

% make "worst" plot
figure(26)
plot(f_ls,c_opt_worst,'DisplayName','opt')
set(gca, 'TickLabelInterpreter', 'tex','FontSize',18);
hold on
plot(f_ls,c_EC_worst,'DisplayName','EC')
plot(f_ls,c_p_worst,'DisplayName','true')
xlabel("frequency (Hz)",'FontSize',20)
ylabel("phase velocity (m/s)",'FontSize',20)
legend('Location','northwest','FontSize',20)
title(sprintf("Worst Case: Error Diff = %.0f\nmu1=%.0f [kPa]; mu2=%.1f [Pa-s]", ...
    diff_worst,mu1_worst,mu2_worst),'FontSize',20)
hold off
if save_bool
    saveas(gcf,fullfile(figure_folder,'globalWorstCase.png'))
end





