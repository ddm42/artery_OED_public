function [optimal_params, phi_hist, c_p, estimation_model] = optimizeGreedy_MayoData(matfileObj,f_range,N_a,...
    opt_crt_fcn,iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl)
% This function solves the OED Problem

% Input:
%       N_a : number of angles to solve for with the greedy algorithm

verbose=0;

% Unpack matfileObj
varlist = who(matfileObj);
reqVars = {'angles','experimental_modelA','metadata_T_all','RF_all'};
assert(all(ismember(reqVars, varlist)))

angles = matfileObj.angles;
experimental_modelA = matfileObj.experimental_modelA;
f = matfileObj.RF_all; % iomechlab cluster: uploads whole variable to RAM, but does not broadcast in parfor loop.

[~,~,~,N_mu,N_psi,N_theta] = size(matfileObj,'RF_all');

% Combine submodels
estimation_model = model_SuperModel({iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl});

% create data_in
data_in = experimental_modelA.data_out;
data_in.verbose = verbose;

% solve estimation problem one time
data_in.RF = f(:,:,:,1,1,1);
estimation_model = estimation_model.solve(data_in);
assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
N_f = length(estimation_model.data_out.c_dispersion);

f_ls = estimation_model.data_out.f_ls;
f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);

% % Calculate theoretical dispersion curve
% f_ls = f_ls(f_ls_idx);
% w_ls = 2*pi*f_ls'; % column vector
% w_ls_sqd = w_ls.^2;
% mu1 = 1000*(metadata_T.elasVal)'; % row vector (CONVERT kPa-->Pa)
% mu2 = (metadata_T.viscVal)'; % row vector
% mu1_sqd = mu1.^2;
% mu2_sqd = mu2.^2;
% rho = 1000; % kg/m^3
% c_p = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity

% Calculate theoretical dispersion curve
dataset_all = matfileObj.dataset_all; 
mechanics_mdl = experimental_modelA.submodels{1};
atcr_mdl = estimation_model.submodels{2};
xs = estimation_model.data_out.xs;
zs = atcr_mdl.data_out.zs;
ts = atcr_mdl.data_out.ts;
fft_mdl = estimation_model.submodels{3};
dispersion_mdl = estimation_model.submodels{4};
c_p = zeros(length(f_ls),N_mu);
for i = 1:N_mu
    % get velocities
    data_in2 = struct();
    data_in2.V = dataset_all(:,:,i);
    data_in2.verbose = 0;
    mechanics_mdl2 = mechanics_mdl;
    mechanics_mdl2 = mechanics_mdl2.solve(data_in2);
    c_p(:,i) = getTheoreticalDispersion(xs, zs, ts, mechanics_mdl2, fft_mdl, dispersion_mdl);
end
c_p = c_p(f_ls_idx,:);

% Greedy Algorithm for choosing angles
data_in = experimental_modelA.data_out;
data_in.verbose = verbose;
k_ls = 1:N_theta;
optimal_params = zeros(N_a,1);
phi_hist = zeros(N_a,1);
f_ij_opt = zeros(size(f(:,:,:,:,:,1)));
N_a_temp = 0;
logFile = 'progress_log_greedy.txt'; % Define log file
while (N_a_temp<N_a)
    % reset m_hat
    N_s = length(k_ls);
    c_hat = zeros(N_f,N_mu,N_psi,N_s);
    parfor s = 1:N_s
        data_in_local = data_in;
        estimation_model_local = estimation_model;
        for j = 1:N_psi
            for i = 1:N_mu
                % combine images
                f_ijs = f_ij_opt(:,:,:,i,j) + f(:,:,:,i,j,s);
    
                % solve estimation problem
                data_in_local.RF = f_ijs;
                estimation_model_local = estimation_model_local.solve(data_in_local);
                assert(all(~isnan(estimation_model_local.data_out.c_dispersion), 'all'))
                c_hat(:,i,j,s) = estimation_model_local.data_out.c_dispersion;

                % progressbar
                % progressbar(N_a_temp/N_a,((find((k_ls==k),1)-1)*N_psi*N_mu+(j-1)*N_mu+(i-1))/((N_theta-N_a_temp)*N_psi*N_mu))
                
                % Write progress to log file (append mode)
                fileID = fopen(logFile, 'a');
                dateTimeString_local = char(datetime('now', 'Format', 'HH:mm:ss'));
                fprintf(fileID, 'Completed: Natemp/Na=%d/%d, s=%d/%d, j=%d/%d, i=%d/%d, Time=%s\n',N_a_temp, N_a, s,N_s, j,N_psi, i,N_mu, dateTimeString_local);
                fclose(fileID);
            end
        end
    end
    % find optimal angle
    phi = opt_crt_fcn(c_hat(f_ls_idx,:,:,:),c_p);
    [phi_hist(N_a_temp+1),s_min] = min(phi);
    k_min = k_ls(s_min);
    k_ls(s_min) = [];
    f_ij_opt = f_ij_opt + f(:,:,:,:,:,s_min);
    f(:,:,:,:,:,s_min) = [];
    N_a_temp = N_a_temp + 1;
    optimal_params(N_a_temp) = angles(k_min);
end
% progressbar(1,1)
end