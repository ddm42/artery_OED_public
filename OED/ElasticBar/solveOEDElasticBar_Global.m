function [optimal_params, opt_crt_vec, m_hat, map_LtoK, k_min] = solveTPElasticBar_Global(seeds_ROI,prior_samples,angles,...
    opt_crt_fcn,err_norm_fcn,regularization_fcn,dsp_fcn,mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl,m0)
% This function solves the Toy OED Problem

% Input:
% - seeds_ROI - list of scatterer domain seeds used for roi.create()
% - prior_samples - list of material property samples from the prior
verbose=0;

% Combine submodels
experimental_modelA = model_SuperModel({mechanics_mdl,imgen_mdl});
experimental_modelB = model_SuperModel({iqdemod_mdl,atcr_mdl});
theoretical_model = mechanics_mdl;
estimationFieldName = dsp_fcn.estimationFieldName;

% Simulate the Experiment for each experimental parameter (angle), 
% scatterer sample, and prior sample - f_:::ijl
N_mu = length(prior_samples);
N_psi = length(seeds_ROI);
N_angles = length(angles);
f_defined = 0;
data_in.verbose = verbose;
f = zeros(1,1,1,N_mu,N_psi,N_angles);
for i = 1:N_mu
    dsp_fcn.(estimationFieldName) = prior_samples(i);
    data_in.dsp_fcn = dsp_fcn;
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
        progressbar((i-1)/N_mu,(j-1)/N_psi)
    end
end
progressbar(1,1)

% Combine Images, Finish Motion Tracking, Solve Estimation Problem
data_in = experimental_modelA.data_out;
data_in.verbose = verbose;
N_k = nchoosek(N_angles,2);
map_LtoK = nchoosek(1:N_angles,2);
m_hat = zeros(N_mu,N_psi,N_k);
for k = 1:N_k
    ls = map_LtoK(k,:);
    for j = 1:N_psi
        for i = 1:N_mu
            % combine images
            f_ijk = f(:,:,:,i,j,ls(1)) + f(:,:,:,i,j,ls(2));

            % finish motion tracking
            data_in.RF = f_ijk;
            experimental_modelB = experimental_modelB.solve(data_in);
            d_ijk = experimental_modelB.data_out.vm;
            
            % solve estimation problem
            calc_est_lss_fcn = @(m) calculate_estimation_loss_fgh(err_norm_fcn,regularization_fcn,theoretical_model,d_ijk,m);
            options = optimoptions('fminunc','Algorithm','trust-region','SpecifyObjectiveGradient',true,'HessianFcn','objective','Display','none');
            m_hat(i,j,k) = fminunc(calc_est_lss_fcn,m0,options);
            progressbar(((k-1)*N_psi*N_mu+(j-1)*N_mu+(i-1))/(N_k*N_psi*N_mu))
        end
    end
end
progressbar(1)

% Calculate optimality criterion vector
opt_crt_vec = opt_crt_fcn(m_hat,prior_samples);

% Choose parameters with minimum opt_crt_vec
[~,k_min] = min(opt_crt_vec);
optimal_ls = map_LtoK(k_min,:);
optimal_params = angles(optimal_ls);

end