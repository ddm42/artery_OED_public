function [RF,experimental_modelA] = generate_RF_ijl(seeds_ROI,V,angles,mechanics_mdl,imgen_mdl)
% This function solves the Toy OED Problem

% Input:
% - seeds_ROI - list of scatterer domain seeds used for roi.create()
% - c - size(c)=[N_omega,N_samples]
% - V - size(V)=[N_pixels_z,N_pixels_x,N_samples]
verbose=0;

% Combine submodels
experimental_modelA = model_SuperModel({mechanics_mdl,imgen_mdl});

% Simulate the Experiment for each experimental parameter (angle), 
% scatterer sample, and prior sample - f_:::ijl
N_mu = size(V,3);
N_psi = length(seeds_ROI);
N_angles = length(angles);
RF_defined = 0;
data_in.verbose = verbose;
RF = zeros(1,1,1,N_mu,N_psi,N_angles);

logFile = 'progress_log_genRF.txt'; % Define log file
pid = feature('getpid');
for i = 1:N_mu
    data_in.V = V(:,:,i);
    for j = 1:N_psi
        experimental_modelA.submodels{2}.roi.seed = seeds_ROI(j);
        for l = 1:N_angles
            experimental_modelA.submodels{2}.imgTq.angles = angles(l);
            experimental_modelA = experimental_modelA.solve(data_in);
            RF_ijl = experimental_modelA.data_out.RF;
            assert(all(~isnan(RF_ijl), 'all'))
            if ~RF_defined
                RF(1:size(RF_ijl,1),1:size(RF_ijl,2),1:size(RF_ijl,3),i,j,l) = RF_ijl;
                RF_defined = 1;
            else
                RF(:,:,:,i,j,l) = RF_ijl;
            end
            
            % Write progress to log file (append mode)
            fileID = fopen(logFile, 'a');
            dateTimeString_local = char(datetime('now', 'Format', 'HH:mm:ss'));
            fprintf(fileID, 'Completed: l=%d, j=%d, i=%d, Time=%s, PID=%d\n', l, j, i, dateTimeString_local, pid);
            fclose(fileID);
        end
        % progressbar((i-1)/N_mu,(j-1)/N_psi)
    end
end
% progressbar(1,1)

end