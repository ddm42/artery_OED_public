function [c_hat1, c_hat2, c_p, estimation_model] = compare2paramSets(lvec1,lvec2,matfileObj,f_range,...
    iqdemod_mdl,atcr_mdl,fft_mdl,dispersion_mdl)
% This function outputs c_hat for 2 parameter sets

verbose=0;

% Unpack matfileObj
varlist = who(matfileObj);
reqVars = {'angles','experimental_modelA','metadata_T_all','RF_all'};
assert(all(ismember(reqVars, varlist)))

experimental_modelA = matfileObj.experimental_modelA;
metadata_T = matfileObj.metadata_T_all;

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
assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
N_f = length(estimation_model.data_out.c_dispersion);

% Initialize RF1 and RF2
size_RF1 = size(RF_all);
size_RF1(end) = [];
RF1 = zeros(size_RF1);
RF2 = RF1;

% Make RF1 and RF2
for l=lvec1
    RF1 = RF1 + RF_all(:,:,:,:,:,l);
end
for l=lvec2
    RF2 = RF2 + RF_all(:,:,:,:,:,l);
end

% Initialize c_hat's
c_hat1 = zeros(N_f,N_mu,N_psi);
c_hat2 = zeros(N_f,N_mu,N_psi);

for j = 1:N_psi
    for i = 1:N_mu
        % Extract required slices outside to reduce overhead
        RF1_ij = RF1(:,:,:,i,j);
        RF2_ij = RF2(:,:,:,i,j);

        % Solve estimation problem for RF1
        data_in.RF = RF1_ij;
        estimation_model = estimation_model.solve(data_in);
        assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
        c_hat1(:,i,j) = estimation_model.data_out.c_dispersion;

        % Solve estimation problem for RF1
        data_in.RF = RF2_ij;
        estimation_model = estimation_model.solve(data_in);
        assert(all(~isnan(estimation_model.data_out.c_dispersion), 'all'))
        c_hat2(:,i,j) = estimation_model.data_out.c_dispersion;
        
        % Progress bar update
        progressbar(((j-1)*N_mu+(i-1))/(N_psi*N_mu))
    end
end
progressbar(1)

% Calculate theoretical dispersion curve
f_ls = estimation_model.data_out.f_ls;
f_ls_idx = f_ls >= f_range(1) & f_ls <= f_range(2);
f_ls = f_ls(f_ls_idx);
w_ls = 2*pi*f_ls'; % column vector
w_ls_sqd = w_ls.^2;
mu1 = 1000*(metadata_T.elasVal)'; % row vector (CONVERT kPa-->Pa)
mu2 = (metadata_T.viscVal)'; % row vector
mu1_sqd = mu1.^2;
mu2_sqd = mu2.^2;
rho = 1000; % kg/m^3
c_p = sqrt(2*(mu1_sqd+w_ls_sqd.*mu2_sqd)./rho./(mu1+sqrt(mu1_sqd+w_ls_sqd.*mu2_sqd))); % "p" for phase velocity

% Filter c_hat to f_range
c_hat1 = c_hat1(f_ls_idx,:,:);
c_hat2 = c_hat2(f_ls_idx,:,:);

end