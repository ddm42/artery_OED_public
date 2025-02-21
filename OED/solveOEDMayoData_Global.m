function [optimal_params, opt_crt_vec, c_hat, f, map_LtoK, k_min] = solveOEDMayoData_Global(seeds_ROI,c_p,V,angles,...
    opt_crt_fcn,mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl)
% This function solves the Toy OED Problem

% Input:
% - seeds_ROI - list of scatterer domain seeds used for roi.create()
% - c_p - size(c)=[N_omega,N_samples]
% - V - size(V)=[N_pixels_z,N_pixels_x,N_samples]
verbose=0;

% Combine submodels
experimental_modelA = model_SuperModel({mechanics_mdl,imgen_mdl});
estimation_model = model_SuperModel({iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl});

% Simulate the Experiment for each experimental parameter (angle), 
% scatterer sample, and prior sample - f_:::ijl
[N_w,N_c] = size(c_p);
N_psi = length(seeds_ROI);
N_angles = length(angles);
f_defined = 0;
data_in.verbose = verbose;
f = zeros(1,1,1,N_c,N_psi,N_angles);
for i = 1:N_c
    data_in.V = V(:,:,i);
    for j = 1:N_psi
        experimental_modelA.submodels{2}.roi.seed = seeds_ROI(j);
        for l = 1:N_angles
            experimental_modelA.submodels{2}.imgTq.angles = angles(l);
            experimental_modelA = experimental_modelA.solve(data_in);
            f_ijl = experimental_modelA.data_out.RF;
            if ~f_defined
                f(1:size(f_ijl,1),1:size(f_ijl,2),1:size(f_ijl,3),i,j,l) = f_ijl;
                f_defined = 1;
            else
                f(:,:,:,i,j,l) = f_ijl;
            end
        end
        progressbar((i-1)/N_c,(j-1)/N_psi)
    end
end
progressbar(1,1)

% Combine Images, Finish Motion Tracking, Solve Estimation Problem
data_in = experimental_modelA.data_out;
data_in.verbose = verbose;
N_k = nchoosek(N_angles,2);
map_LtoK = nchoosek(1:N_angles,2);
c_hat = zeros(N_w+1,N_c,N_psi,N_k);
for k = 1:N_k
    ls = map_LtoK(k,:);
    for j = 1:N_psi
        for i = 1:N_c
            % combine images
            f_ijk = f(:,:,:,i,j,ls(1)) + f(:,:,:,i,j,ls(2));

            % solve estimation problem
            data_in.RF = f_ijk;
            estimation_model = estimation_model.solve(data_in);
            c_hat(:,i,j,k) = estimation_model.data_out.c_dispersion;
            
            % progressbar
            progressbar(((k-1)*N_psi*N_c+(j-1)*N_c+(i-1))/(N_k*N_psi*N_c))
        end
    end
end
progressbar(1)

% Remove w=0 from c_hat
c_hat = c_hat(2:end,:,:,:);

% Calculate optimality criterion vector
opt_crt_vec = opt_crt_fcn(c_hat,c_p);

% Choose parameters with minimum opt_crt_vec
[~,k_min] = min(opt_crt_vec);
optimal_ls = map_LtoK(k_min,:);
optimal_params = angles(optimal_ls);

end