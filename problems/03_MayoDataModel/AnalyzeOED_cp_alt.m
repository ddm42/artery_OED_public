% Daniel Michael - ddm42
%
% Purpose: to make graphics for analysis of OED problem
% "cp_alt" was referring to getting dispersion curves from the theoretical
% particle velocity data
clc; clear;

%% Variables
problem_filename = "MayoDataOED";
N_scat = 1000;
k_downsample_desired = 3;
seed = 43;
% save_bool = true;

%% Add Path
% Thinkpad
% addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
% addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
% data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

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
data_folder2 = data_folder;
problem_filename2 = problem_filename;
load(fullfile(data_folder,problem_filename,"MayoDataOED_c_hat_15_10_31_20250318_213506.mat"))
data_folder = data_folder2;
problem_filename = problem_filename2;
load(fullfile(data_folder,problem_filename,"MayoDataOED_RF_ijl_combined_data_15_10_31_20250311.mat"),'metadata_T_all','experimental_modelA')
data_folder = data_folder2;
problem_filename = problem_filename2;
figure_folder = fullfile(data_folder,problem_filename,'Figures','cp_alt');

%% Recompute c_p using ground truth velocities
% extract f_ls
f_ls = estimation_model.submodels{1,4}.data_out.f_ls;
f_range = [100,600]; % [min,max] Hz
f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);
f_ls = f_ls(f_ls_idx);

% Import Mayo Data
data_folder_Mayo = fullfile(data_folder,"ML_Data_2025","a");
data_folder_Mayo = string(data_folder_Mayo{1}(1:end-1));
data_filename_Mayo = "Dataset_5pos_both_small.mat";
load(strcat(data_folder_Mayo,data_filename_Mayo))
[metadata_T,dataset] = MayoData_postprocessing(dataset,profiles,elasVal,viscVal);
clear elasVal viscVal profiles groups

% Extract theoretical velocity associated with i_best
[~, i_T] = ismember(metadata_T_all{:,:}, metadata_T{:,:}, 'rows');
mechanics_mdl = experimental_modelA.submodels{1};
data_in2.verbose = 0;

atcr_mdl = estimation_model.submodels{2};
fft_mdl = estimation_model.submodels{3};
dispersion_mdl = estimation_model.submodels{4};
submodels_t = {fft_mdl,dispersion_mdl};
dispersion_mdl_t = model_SuperModel(submodels_t);
data_in3.xs = estimation_model.data_out.xs;
data_in3.zs = atcr_mdl.data_out.zs;
data_in3.ts = atcr_mdl.data_out.ts;

c_p = zeros(length(f_ls),length(i_T));
for j = 1:length(i_T)
    data_in2.V = dataset(:,:,i_T(j)); 
    mechanics_mdl = mechanics_mdl.solve(data_in2);
    vm_t = mechanics_mdl.get_velocities(estimation_model.data_out.xs,atcr_mdl.data_out.zs,atcr_mdl.data_out.ts,1);

    % calculate theoretical dispersion curve (ALT.)
    data_in3.vm = vm_t;
    dispersion_mdl_t = dispersion_mdl_t.solve(data_in3);
    c_p(:,j) = dispersion_mdl_t.data_out.c_dispersion(f_ls_idx);
end

%% Switch Optimization Criterion
optcrtcase = 1;
switch optcrtcase
    case 1 % EBR
        OptCrtHdl = @OptCrtEBR;
        OptCrtStr = "EBR";
        OptCrtClrbrLbl = "Empirical Bayes' Risk";
        opt_crt_vec = OptCrtEBR(c_hat,c_p);

    case 2 % Variance
        OptCrtHdl = @OptCrtVariance;
        OptCrtStr = "Var";
        OptCrtClrbrLbl = "Variance";
        opt_crt_vec = OptCrtVariance(c_hat,c_p);
end
[~,k_min] = min(opt_crt_vec);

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
title(sprintf("Optimality Criterion: minimum at (%.0f,%.0f) degrees",anglesDeg(l1),anglesDeg(l2)))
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
saveas(gcf,fullfile(figure_folder,'globalEBR.png'))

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
boxplot(log(SSE_pk),groupings,Labels=[sprintf("\\xi^*:{%d,%d}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC1}:{%d,%d}°",EC1,EC2),sprintf("\\xi_{EC2}:{%d,%d}°",EC1,EC3),sprintf("\\xi_{EC3}:{%d,%d}°",EC2,EC3),"\xi_{other}"])
set(gca, 'TickLabelInterpreter', 'tex','FontSize',14);
ylabel('Log Error: log($\|\hat{c} - c\|^2_2$)',"Interpreter","latex","FontSize",20)
title("Parameter Comparison")
saveas(gcf,fullfile(figure_folder,'globalLogError.png'))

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
best_EC_pair = 2;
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
xlabel('Error: $\|\hat{c} - c\|^2_2$', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);
title('\xi^* vs. \xi_{EC}', 'FontSize', 20);
legend({sprintf("\\xi^*:{%d,%d}°",anglesDeg(l1),anglesDeg(l2)),sprintf("\\xi_{EC}:{%d,%d}°",EC1,EC3),'mean_{opt}','mean_{EC}'}, 'Location', 'northeast','FontSize',16);
saveas(gcf,fullfile(figure_folder,'globalErrorHist.png'))

hold off

%% Histogram for Optimal vs. EC3
figure(16)

% Calculate SSE difference
SSE_diff = SSE_opt-SSE_EC;

% Plot histograms
h_diff = histogram(SSE_diff, 'Normalization', 'probability');%, 'FaceAlpha', 0.7);
% h1.NumBins = 100;

% Labels and title
xlabel('Error Difference', 'Interpreter', 'latex', 'FontSize', 20);
ylabel('Probability', 'FontSize', 20);
title('Error Difference (Optimal - EC)', 'FontSize', 16);
saveas(gcf,fullfile(figure_folder,'globalErrorDiffHist.png'))

hold off

%% Make plot of best and worst improvement
k_ECs = [k_EC1,k_EC2,k_EC3];
k_EC = k_ECs(2);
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

% extract material properties
mu1_best = metadata_T_all.elasVal(i_best);
mu2_best = metadata_T_all.viscVal(i_best);
mu1_worst = metadata_T_all.elasVal(i_worst);
mu2_worst = metadata_T_all.viscVal(i_worst);

% make "best" plot
figure(20)
plot(f_ls,c_opt_best,'DisplayName','opt')
hold on
plot(f_ls,c_EC_best,'DisplayName','EC')
plot(f_ls,c_p_best,'DisplayName','true')
xlabel("frequency (cycles/s)")
ylabel("wavespeed (m/s)")
legend('Location','northwest')
title(sprintf("Best Case: Error Diff = %.0f; mu1=%.0f [kPa]; mu2=%.1f [Pa-s]",diff_best,mu1_best,mu2_best))
hold off

% make "worst" plot
figure(21)
plot(f_ls,c_opt_worst,'DisplayName','opt')
hold on
plot(f_ls,c_EC_worst,'DisplayName','EC')
plot(f_ls,c_p_worst,'DisplayName','true')
xlabel("frequency (cycles/s)")
ylabel("wavespeed (m/s)")
legend('Location','northwest')
title(sprintf("Worst Case: Error Diff = %.0f; mu1=%.0f [kPa]; mu2=%.1f [Pa-s]",diff_worst,mu1_worst,mu2_worst))
hold off






