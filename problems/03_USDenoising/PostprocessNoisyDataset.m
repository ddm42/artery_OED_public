% Daniel Michael - ddm42
% Purpose: package the field II samples in an HDF5 file for easy use with
% denoising.
clc; clear;

%% Variables
save_bool = true;
problem_filename = '03_USDenoising_GenerateNoisyDataset';

%% Add Path (Modify accordingly for different systems)
addpath(genpath("/home/ddm42/artery_OED/"))
addpath("/home/ddm42/FieldII/")
data_folder = '/data/ddm42/artery_OED/';

%% Get Filenames
filename_prefix = '20250301';
filename_suffix = '_OnlyDataset.mat';

files = dir(fullfile(data_folder, problem_filename, strcat(problem_filename, '_', filename_prefix, '*', filename_suffix)));
filenames = {files.name};

%% Variable Information
var_names = {"u_ls"; "k_ls"; "phi_ls"; "varphi_ls"; "V_estimated"; "V_theoretical"; "IQ_observed"};
var_units = {"m"; "cycles/m"; "rad"; "rad"; "m/s"; "m/s"; "N/A"};
var_symbols = {"u_0"; "k"; "\phi"; "\varphi"; "v"; "v_T"; "q"};
var_descriptions = {"shear wave (displacement) amplitude"; "shear wave wavenumber";
    "shear wave angle that indicates direction of travel"; "shear wave phase angle";
    "observed particle velocities (using ultrasound)"; "theoretical particle velocities (from shear wave equation)";
    "I/Q demodulated ultrasound images"};

const_names = {"xs"; "zs"};
const_units = {"m"; "m"};
const_symbols = {"x"; "z"};
const_descriptions = {"pixel x-coordinates (dimension 2 of V)"; "pixel z-coordinates (dimension 1 of V)"};

%% Create HDF5 File Directory
if save_bool
    h5_filename = strcat(problem_filename, '_', filename_prefix, '_combined.h5');
    [status, msg, msgID] = mkdir(fullfile(data_folder, problem_filename));
    if status
        h5_filepath = fullfile(data_folder, problem_filename, h5_filename);
    else
        error(msgID, msg)
    end
end

%% Process Each Variable Independently to Avoid Memory Issues
for j = 1:length(var_names)
    var_name = var_names{j};
    fprintf('Processing variable: %s\n', var_name);

    h5_var_path = sprintf('/%s', var_name);
    
    % Initialize variable for first file
    first_file = true;
    
    for i = 1:length(filenames)
        % Load only the necessary variable
        filename = filenames{i};
        filepath = fullfile(data_folder, problem_filename, filename);
        file_data = load(filepath, var_name, 'N_samples'); % Load only variable + N_samples
        
        if ~isfield(file_data, var_name)
            error('Variable %s not found in file %s', var_name, filename);
        end
        
        var_temp = file_data.(var_name);
        
        % Find dimension matching N_samples for concatenation
        cat_dim = find(size(var_temp) == file_data.N_samples, 1);
        if isempty(cat_dim)
            error('N_samples dimension not found for variable %s in file %s', var_name, filename);
        end
        
        % Write to HDF5: Append or Create
        if first_file
            % First file: Create dataset
            data_dims = size(var_temp);
            data_dims(cat_dim) = Inf;
            start = ones(1,length(size(var_temp)));
            if isreal(var_temp)
                h5create(h5_filepath, h5_var_path, data_dims, 'Chunksize', size(var_temp), 'Datatype', class(var_temp));
                h5write(h5_filepath, h5_var_path, var_temp, start, size(var_temp));
            else
                h5_var_path_real = fullfile(h5_var_path,'real');
                h5_var_path_imag = fullfile(h5_var_path,'imag');
                
                h5create(h5_filepath, h5_var_path_real, data_dims, 'Chunksize', size(var_temp), 'Datatype', class(var_temp));
                h5create(h5_filepath, h5_var_path_imag, data_dims, 'Chunksize', size(var_temp), 'Datatype', class(var_temp));
                
                h5write(h5_filepath, h5_var_path_real, real(var_temp), start, size(var_temp));
                h5write(h5_filepath, h5_var_path_imag, imag(var_temp), start, size(var_temp));
            end
            first_file = false;
        else
            % Append new data along cat_dim
            start = ones(1,length(size(var_temp)));
            start(cat_dim) = 1 + (i-1)*(file_data.N_samples);
            if isreal(var_temp)
                h5write(h5_filepath, h5_var_path, var_temp, start, size(var_temp));
            else
                h5write(h5_filepath, h5_var_path_real, real(var_temp), start, size(var_temp));
                h5write(h5_filepath, h5_var_path_imag, imag(var_temp), start, size(var_temp));
            end
            
        end
    end

    % Store metadata (only once)
    h5writeatt(h5_filepath, h5_var_path, 'units', var_units{j});
    h5writeatt(h5_filepath, h5_var_path, 'latex_str', var_symbols{j});
    h5writeatt(h5_filepath, h5_var_path, 'description', var_descriptions{j});
end

%% Process Constant Variables (Do Not Need Concatenation)
for k = 1:length(const_names)
    const_name = const_names{k};
    fprintf('Processing constant variable: %s\n', const_name);

    % Load from the first file only
    filepath = fullfile(data_folder, problem_filename, filenames{1});
    file_data = load(filepath, const_name);
    
    % Save directly
    h5_var_path = sprintf('/%s', const_name);
    h5create(h5_filepath, h5_var_path, size(file_data.(const_name)), 'Datatype', class(file_data.(const_name)));
    h5write(h5_filepath, h5_var_path, file_data.(const_name));

    % Store metadata
    h5writeatt(h5_filepath, h5_var_path, 'units', const_units{k});
    h5writeatt(h5_filepath, h5_var_path, 'latex_str', const_symbols{k});
    h5writeatt(h5_filepath, h5_var_path, 'description', const_descriptions{k});
end

disp('HDF5 file created successfully.');
