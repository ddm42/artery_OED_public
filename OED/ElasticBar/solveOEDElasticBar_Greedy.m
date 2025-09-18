function [optimal_params, phi_hist] = solveOEDElasticBar_Greedy(seeds_ROI,prior_samples,angles,N_a,...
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
N_theta = length(angles);
assert(N_a<=N_theta,"N_theta>N_a");
f_defined = 0;
data_in.verbose = verbose;
f = zeros(1,1,1,N_mu,N_psi,N_theta);
for i = 1:N_mu
    dsp_fcn.(estimationFieldName) = prior_samples(i);
    data_in.dsp_fcn = dsp_fcn;
    for j = 1:N_psi
        experimental_modelA.submodels{2}.roi.seed = seeds_ROI(j);
        for l = 1:N_theta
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

% Greedy Algorithm for choosing angles
data_in = experimental_modelA.data_out;
data_in.verbose = verbose;
xi_star = zeros(1,1,1,1,1,N_theta); % optimal parameter vector
k_ls = 1:N_theta;
optimal_params = zeros(N_a,1);
phi_hist = zeros(N_a,1);
N_a_temp = 0;
while (N_a_temp<N_a)
    % reset m_hat
    m_hat = zeros(N_mu,N_psi,N_theta);
    for k = k_ls
        % add e_k to xi_star
        e_k = zeros(1,1,1,1,1,N_theta);
        e_k(k) = 1;
        xi_k = xi_star + e_k;
        for j = 1:N_psi
            for i = 1:N_mu
                % combine images (f_ijk = sum_l(f_ijl.*xi_k_l))
                f_ijk = sum(f(:,:,:,i,j,:).*xi_k,6); % 6D array --> 3D array
    
                % finish motion tracking
                data_in.RF = f_ijk;
                experimental_modelB = experimental_modelB.solve(data_in);
                d_ijk = experimental_modelB.data_out.vm;
                
                % solve estimation problem
                calc_est_lss_fcn = @(m) calculate_estimation_loss_fgh(err_norm_fcn,regularization_fcn,theoretical_model,d_ijk,m);
                options = optimoptions('fminunc','Algorithm','trust-region','SpecifyObjectiveGradient',true,'HessianFcn','objective','Display','none');
                m_hat(i,j,k) = fminunc(calc_est_lss_fcn,m0,options);
                progressbar(N_a_temp/N_a,((find((k_ls==k),1)-1)*N_psi*N_mu+(j-1)*N_mu+(i-1))/((N_theta-N_a_temp)*N_psi*N_mu))
                % progressbar(N_a_temp/N_a,find((k_ls==k),1)/(N_theta-N_a_temp),(j-1)/N_psi,(i-1)/N_mu)
%                 progressbar(((k-1)*N_psi*N_mu+(j-1)*N_mu+(i-1))/(N_theta*N_psi*N_mu)) % not completely accurate anymore
            end
        end
    end
    % find optimal angle to add to xi_star
    phi = zeros(N_theta,1);
    phi(k_ls) = opt_crt_fcn(m_hat(:,:,k_ls),prior_samples);
    [phi_hist(N_a_temp+1),k_ls_min_idx] = min(phi(k_ls));
    k_min = k_ls(k_ls_min_idx);
    k_ls(k_ls_min_idx) = [];
    xi_star(k_min) = 1;
    N_a_temp = N_a_temp + 1;
    optimal_params(N_a_temp) = angles(k_min);
end
progressbar(1,1)
end