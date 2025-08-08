function EBR = OptCrtEBR(c_hat,c)
% Inputs
%
% - c_hat - size(c_hat) = [:,...,:, N_priorSamples,N_scattererSamples,N_experimentalParams]

% c_dims represents the number of unlabeled dimensions.
c_dims = 1; %  consider making this an input argument

N_mu = size(c_hat,c_dims+1); % N_priorSamples
N_psi = size(c_hat,c_dims+2); % N_scattererSamples
N_xi = size(c_hat,c_dims+3); % N_experimentalParams

% sum along c_dims
E = c_hat-c; % error
SE = E.^2; % squared error
if c_dims % sum of squared error
    SSE = reshape(mean(SE,1:c_dims,'omitnan'),[N_mu,N_psi,N_xi]); 
else
    SSE = SE;
end
SSE(isinf(SSE)) = NaN; % Inf --> NaN

% compute EBR
EBR = reshape(mean(SSE,[1 2],"omitnan"),[N_xi,1]); % Empirical Bayes' Risk vector
end