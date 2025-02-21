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
filename_prefix1 = 'ijk_1_10_31';
filename_prefix2 = 'ijk_2_10_31';

files1 = dir(fullfile(data_folder, problem_filename, strcat(problem_filename, '_', filename_prefix1, '*')));
files2 = dir(fullfile(data_folder, problem_filename, strcat(problem_filename, '_', filename_prefix2, '*')));

filenames = {files1.name, files2.name};

%% Initialize Concatenation Variables
index_ls_all = [];

%% Process Each Variable
for i = 1:length(filenames)
    % Load only the necessary variable
    filename = filenames{i};
    filepath = fullfile(data_folder, problem_filename, filename);
    file_data = load(filepath,'index_ls'); 

    index_ls_temp = file_data.index_ls;

    % Concatenate index_ls's
    index_ls_all = cat(2, index_ls_all, index_ls_temp);
end

%% Save in MAT-file -v7.3 format for optimal memory use when reloaded
var_filename = 'MayoDataOED_RF_ijl_combined_data_15_10_31_20250311.mat';
save_path = fullfile(data_folder, problem_filename,var_filename);
save(save_path, 'index_ls_all', '-append');

fprintf('Data successfully saved to %s\n', save_path);
