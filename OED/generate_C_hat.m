function [c_hat, c_p, estimation_model, f_ls] = generate_C_hat(lvec,matfileObj,f_range,...
    iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl)
% This function outputs c_hat for a parameter set

verbose=0;

% Unpack matfileObj
varlist = who(matfileObj);
reqVars = {'angles','experimental_modelA','metadata_T','RF_all'};
assert(all(ismember(reqVars, varlist)))

experimental_modelA = matfileObj.experimental_modelA;
metadata_T = matfileObj.metadata_T;

RF_all = matfileObj.RF_all; % iomechlab cluster: uploads whole variable to RAM, but does not broadcast in parfor loop.
[~,~,~,N_mu,N_psi,~] = size(matfileObj,'RF_all');

% Combine submodels
estimation_model = model_SuperModel({iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl});

% create data_in
data_in = experimental_modelA.data_out;
data_in.verbose = verbose;

% solve estimation problem one time
data_in.RF = RF_all(:,:,:,1,1,1);
estimation_model = estimation_model.solve(data_in);
% assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
N_f = length(estimation_model.data_out.c_dispersion);

% Initialize RF1 and RF2
size_RF = size(RF_all);
size_RF(end) = [];
RF = zeros(size_RF);

% Make RF1 and RF2
for l=lvec
    RF = RF + RF_all(:,:,:,:,:,l);
end

% Initialize c_hat's
c_hat = zeros(N_f,N_mu,N_psi);

for j = 1:N_psi
    for i = 1:N_mu
        % Extract required slices outside to reduce overhead
        RF_ij = RF(:,:,:,i,j);

        % Solve estimation problem for RF1
        data_in.RF = RF_ij;
        estimation_model = estimation_model.solve(data_in);
        % assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
        c_hat(:,i,j) = estimation_model.data_out.c_dispersion;
        
        % Progress bar update
        progressbar(((j-1)*N_mu+(i-1))/(N_psi*N_mu))
    end
end
progressbar(1)

f_ls = estimation_model.data_out.f_ls;
f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);

% % Calculate theoretical dispersion curve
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

% Filter c_hat to f_range
c_hat = c_hat(f_ls_idx,:,:);
c_p = c_p(f_ls_idx,:);
f_ls = f_ls(f_ls_idx);

end