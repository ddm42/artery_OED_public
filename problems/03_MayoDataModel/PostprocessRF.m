% Daniel Michael - ddm42
%
% Purpose: Combine Q and Table for optimization algorithms
clc; clear;

%% Variables
save_bool = true;
problem_filename = 'MayoDataOED';

%% Add Path (Modify accordingly for different systems)
addpath(genpath("/home/ddm42/artery_OED/"))
addpath("/home/ddm42/FieldII/")
data_folder = '/data/ddm42/artery_OED/';

%% Get Filenames
filename_prefix = 'RF_ijl_fullwave_15_1_31';
files = dir(fullfile(data_folder, problem_filename, strcat(problem_filename, '_', filename_prefix, '*')));
filenames = {files.name};

%% Initialize Concatenation Variables
RF_all = [];
roi_seeds_all = [];
% metadata_T_all = [];
% index_ls_all = [];

%% Process Each Variable
for i = 1:length(filenames)
    % Load only the necessary variable
    filename = filenames{i};
    filepath = fullfile(data_folder, problem_filename, filename);
    file_data = load(filepath, 'RF', 'roi_seeds'); 

    % Concatenate roi_seeds
    roi_seeds = file_data.roi_seeds;
    roi_seeds_all = cat(1, roi_seeds_all, roi_seeds);

    % Concatenate q's along the fourth dimension
    RF_temp = file_data.RF;
    RF_all = cat(5, RF_all, RF_temp);
    
    % Concatenate metadata_T from all the files together
    % T_temp = file_data.metadata_T;
    % metadata_T_all = [metadata_T_all; T_temp];
end

%% Save in MAT-file -v7.3 format for optimal memory use when reloaded
dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
[~,~,~,N_mu,N_psi,N_theta] = size(RF_all);
var_filename = sprintf('%s_RF_ijl_fullwave_combined_data_%.0f_%.0f_%.0f_%s.mat',problem_filename,N_mu,N_psi,N_theta,dateTimeString);
save_path = fullfile(data_folder, problem_filename,var_filename);
save(save_path, 'RF_all', 'roi_seeds_all', '-v7.3');

%% Process Constant Variables (Do Not Need Concatenation)
% Load and save variables "experimental_modelA", "roi_seeds", and "angles" to the matfile from filenames{1}
file_data_const = load(fullfile(data_folder, problem_filename, filenames{1}), 'experimental_modelA','angles','index_ls','metadata_T');
save(save_path, '-struct', 'file_data_const', '-append');

fprintf('Data successfully saved to %s\n', save_path);
