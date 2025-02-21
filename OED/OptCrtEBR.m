function EBR = OptCrtEBR(c_hat,c)
% Inputs
%
% - c_hat - size(c_hat) = [:,...,:, N_priorSamples,N_scattererSamples,N_experimentalParams]

c_dims = length(size(c))-1; % number of extra dimensions
E = c_hat-c; % error
SE = E.^2; % squared error
if c_dims % mean squared error
    SSE = squeeze(sum(SE,1:c_dims)); 
else
    SSE = SE;
end
EBR = squeeze(mean(SSE,[1 2])); % Empirical Bayes' Risk vector
end