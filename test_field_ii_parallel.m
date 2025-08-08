% Test Field II parallel execution with different parameters per worker
% This test verifies that each parfor worker gets independent Field II instances

clc; clear;

% Add Field II to path (adjust path as needed)
addpath("/Users/ddm42/gitRepos/FieldII/m_files/")

fprintf('=== Testing Field II Parallel Independence ===\n\n');

%% Test 1: Different sound speeds per worker
fprintf('Test 1: Setting different sound speeds per worker\n');
sound_speeds = [1480, 1540, 1600, 1660]; % Different c values
N_workers = length(sound_speeds);

% Store results from each worker
worker_results = cell(N_workers, 1);

parfor worker_id = 1:N_workers
    % Initialize Field II for this worker
    field_init();
    
    % Set different sound speed for each worker
    set_field('c', sound_speeds(worker_id));
    
    % Create a simple transducer to test parameters
    f0 = 5e6; % 5 MHz
    BW = 0.6;
    Tx = xdc_linear_array(64, 0.3e-3, 20e-3, 0, 0, 1, 0, [0.5 1.5]*f0);
    
    % Get current Field II parameters
    c_value = get_field('c');
    fs_value = get_field('fs');
    
    % Store results with worker identification
    worker_results{worker_id} = sprintf(...
        'Worker %d: c=%.0f m/s, fs=%.0f Hz, Expected c=%.0f m/s', ...
        worker_id, c_value, fs_value, sound_speeds(worker_id));
    
    % Clean up transducer
    xdc_free(Tx);
    field_end();
end

% Display results
for i = 1:N_workers
    fprintf('%s\n', worker_results{i});
end

%% Test 2: Different sampling frequencies per worker
fprintf('\nTest 2: Setting different sampling frequencies per worker\n');
sampling_freqs = [50e6, 100e6, 150e6, 200e6]; % Different fs values
N_workers = length(sampling_freqs);

worker_results = cell(N_workers, 1);

parfor worker_id = 1:N_workers
    % Initialize Field II for this worker
    field_init();
    
    % Set different sampling frequency for each worker
    set_field('fs', sampling_freqs(worker_id));
    set_field('c', 1540); % Keep sound speed constant
    
    % Get current Field II parameters
    c_value = get_field('c');
    fs_value = get_field('fs');
    
    % Store results
    worker_results{worker_id} = sprintf(...
        'Worker %d: fs=%.0f Hz, c=%.0f m/s, Expected fs=%.0f Hz', ...
        worker_id, fs_value, c_value, sampling_freqs(worker_id));
    
    field_end();
end

% Display results
for i = 1:N_workers
    fprintf('%s\n', worker_results{i});
end

%% Test 3: Create different transducers with different parameters
fprintf('\nTest 3: Creating different transducers per worker\n');
transducer_configs = [
    struct('N_elements', 32, 'pitch', 0.2e-3, 'f0', 3e6);
    struct('N_elements', 64, 'pitch', 0.3e-3, 'f0', 5e6);
    struct('N_elements', 128, 'pitch', 0.1e-3, 'f0', 7e6);
    struct('N_elements', 96, 'pitch', 0.25e-3, 'f0', 6e6);
];
N_workers = length(transducer_configs);

worker_results = cell(N_workers, 1);

parfor worker_id = 1:N_workers
    % Initialize Field II for this worker
    field_init();
    set_field('c', 1540);
    
    % Create transducer with worker-specific parameters
    config = transducer_configs(worker_id);
    
    Tx = xdc_linear_array(config.N_elements, config.pitch, 20e-3, ...
                          0, 0, 1, 0, [0.5 1.5]*config.f0);
    
    % Get transducer information (this calls Field II internally)
    xdc_show(Tx);
    
    % Store configuration info
    worker_results{worker_id} = sprintf(...
        'Worker %d: %d elements, pitch=%.1f μm, f0=%.1f MHz', ...
        worker_id, config.N_elements, config.pitch*1e6, config.f0/1e6);
    
    % Clean up
    xdc_free(Tx);
    field_end();
end

% Display results
for i = 1:N_workers
    fprintf('%s\n', worker_results{i});
end

%% Test 4: Simultaneous field simulations with different phantoms
fprintf('\nTest 4: Running simultaneous simulations with different phantoms\n');
N_workers = 4;
worker_results = cell(N_workers, 1);

parfor worker_id = 1:N_workers
    % Initialize Field II
    field_init();
    set_field('c', 1540);
    set_field('fs', 100e6);
    
    % Create transducer
    f0 = 5e6;
    Tx = xdc_linear_array(64, 0.3e-3, 20e-3, 0, 0, 1, 0, [0.5 1.5]*f0);
    Rx = xdc_linear_array(64, 0.3e-3, 20e-3, 0, 0, 1, 0, [0.5 1.5]*f0);
    
    % Create different phantom for each worker
    N_scatterers = 100 * worker_id; % Different number of scatterers
    phantom_positions = [rand(N_scatterers,1)*10e-3, ...  % x: 0-10mm
                        zeros(N_scatterers,1), ...        % y: 0mm  
                        10e-3 + rand(N_scatterers,1)*20e-3]; % z: 10-30mm
    phantom_amplitudes = ones(N_scatterers,1);
    
    % Set excitation
    excitation = sin(2*pi*f0*(0:1/100e6:2/f0));
    xdc_excitation(Tx, excitation);
    
    % Focus transmit beam
    xdc_focus(Tx, 0, [0 0 20e-3]);
    xdc_focus(Rx, 0, [0 0 20e-3]);
    
    % Calculate field (this is the actual Field II computation)
    tic;
    [rf_data, t] = calc_scat_multi(Tx, Rx, phantom_positions, phantom_amplitudes);
    computation_time = toc;
    
    % Store results
    worker_results{worker_id} = sprintf(...
        'Worker %d: %d scatterers, RF size: %dx%d, Time: %.2f sec', ...
        worker_id, N_scatterers, size(rf_data,1), size(rf_data,2), computation_time);
    
    % Clean up
    xdc_free(Tx);
    xdc_free(Rx);
    field_end();
end

% Display results
for i = 1:N_workers
    fprintf('%s\n', worker_results{i});
end

fprintf('\n=== Test Complete ===\n');
fprintf('If all tests show different values per worker, Field II instances are independent!\n');