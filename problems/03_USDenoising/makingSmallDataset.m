load("G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\03_USDenoising_GenerateNoisyDataset\03_USDenoising_GenerateNoisyDataset_combined_20250224_194741.mat")

%% Load dataset for loop
small_N = 10;
N_samples = 2500;
% extract from each variable
fieldnames = ["k_ls";"phi_ls";"u_ls";"varphi_ls"];
for i = 1:length(fieldnames)
    fieldname = fieldnames(i);
    % concatenate variables
    value = dataset.(fieldname);
    dataset.(fieldname) = value(1:small_N);
end

% extract from each variable
fieldnames = ["V_estimated";"V_theoretical"];
for i = 1:length(fieldnames)
    fieldname = fieldnames(i);
    % concatenate variables
    value = dataset.(fieldname);
    dataset.(fieldname) = value(:,:,1:small_N);
end

% save("G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\03_USDenoising_GenerateNoisyDataset\03_USDenoising_GenerateNoisyDataset_small_20250224_194741.mat","dataset")