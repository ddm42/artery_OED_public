function [optimal_params, opt_crt_vec, c_hat, c_p, map_LtoK, k_min, estimation_model] = optimizeES_RectPhant(matfileObj,f_range,...
    opt_crt_fcn,submodels)
% This function solves the OED Problem

% unpack submodels
iqdemod_mdl = submodels.iqdemod_mdl;
atcr_mdl = submodels.atcr_mdl;
fft_mdlL = submodels.fft_mdlL;
fft_mdlR = submodels.fft_mdlR;
dspn_mdlL = submodels.dspn_mdlL;
dspn_mdlR = submodels.dspn_mdlR;

verbose=0;

% Unpack matfileObj
varlist = who(matfileObj);
reqVars = {'angles','experimental_modelA','metadata_T','RF_all'};
assert(all(ismember(reqVars, varlist)))

angles = matfileObj.angles;
experimental_modelA = matfileObj.experimental_modelA;
RF_all = matfileObj.RF_all; 
metadata_T = matfileObj.metadata_T;

[~,~,~,N_mu,N_psi,N_theta] = size(matfileObj,'RF_all');

% Combine submodels
estimation_model = model_SuperModel({iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl});

% create data_in
data_in = experimental_modelA.data_out;
data_in.verbose = verbose;
N_k = nchoosek(N_theta,2);
map_LtoK = nchoosek(1:N_theta,2);

% solve estimation problem one time
data_in.RF = RF_all(:,:,:,1,1,1);
estimation_model = estimation_model.solve(data_in);
% assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
N_f = length(estimation_model.data_out.c_dispersion);
c_hat = zeros(N_f,N_mu,N_psi,N_k);

logFile = 'progress_log_optimizeGlobal.txt'; % Define log file

parfor k = 1:N_k
    estimation_model_local = estimation_model;
    data_in_local = data_in;
    ls = map_LtoK(k,:);
    RF_k = sum(RF_all(:,:,:,:,:,ls),6);

    for j = 1:N_psi
        for i = 1:N_mu
            % Solve estimation problem
            data_in_local.RF = RF_k(:,:,:,i,j);
            estimation_model_local = estimation_model_local.solve(data_in_local);
            % assert(all(~isnan(estimation_model_local.data_out.c_dispersion), 'all'))
            c_hat(:,i,j,k) = estimation_model_local.data_out.c_dispersion;

            % Progress bar update
            % progressbar(((k-1)*N_psi*N_mu+(j-1)*N_mu+(i-1))/(N_k*N_psi*N_mu))

            % Write progress to log file (append mode)
            fileID = fopen(logFile, 'a');
            dateTimeString_local = char(datetime('now', 'Format', 'HH:mm:ss'));
            fprintf(fileID, 'Completed: k=%d, j=%d, i=%d, Time=%s\n', k, j, i, dateTimeString_local);
            fclose(fileID);
        end
    end
end
% progressbar(1)

f_ls = estimation_model.data_out.f_ls;
f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);

% Calculate theoretical dispersion curve
% f_ls = f_ls(f_ls_idx);
% w_ls = 2*pi*f_ls'; % column vector
% w_ls_sqd = w_ls.^2;
% mu1 = 1000*(metadata_T.elasVal)'; % row vector (CONVERT kPa-->Pa)
% mu2 = (metadata_T.viscVal)'; % row vector
% mu1_sqd = mu1.^2;
% mu2_sqd = mu2.^2;
% rho = 1000; % kg/m^3
% c_p = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity

% % Calculate theoretical dispersion curve
experimental_modelB = experimental_modelA;
[~,mech_idx] = experimental_modelB.getSubmodel("model_MayoData");
experimental_modelB.submodels{mech_idx}.ARFx = -.0085; % no noise
supermodel = model_SuperModel([estimation_model.submodels,experimental_modelB.submodels]);
dataset_all = matfileObj.dataset_all; 
c_p = zeros(length(f_ls),N_mu);
parfor p = 1:N_mu
    dataset_i = metadataToVDataset(metadata_T,dataset_all,metadata_T(p,:));
    c_p(:,p) = getTheoreticalDispersion(supermodel,dataset_i);
end
c_p = c_p(f_ls_idx,:);

% Filter c_hat to f_range
c_hat = c_hat(f_ls_idx,:,:,:);

% Calculate optimality criterion vector
opt_crt_vec = opt_crt_fcn(c_hat,c_p);

% Choose parameters with minimum opt_crt_vec
[~,k_min] = min(opt_crt_vec);
optimal_ls = map_LtoK(k_min,:);
optimal_params = angles(optimal_ls);

end