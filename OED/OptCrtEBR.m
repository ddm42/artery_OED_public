function EBR = OptCrtEBR(c_hat,c)
% Inputs
%
% - c_hat - size(c_hat) = [:,...,:, N_priorSamples,N_scattererSamples,N_experimentalParams]

size_c_hat = size(c_hat);

c_dims = length(size_c_hat)-3; % number of extra dimensions
E = c_hat-c; % error
SE = E.^2; % squared error
if c_dims % sum of squared error
    SSE = reshape(sum(SE,1:c_dims,'omitnan'),size_c_hat(end-2:end)); 
else
    SSE = SE;
end
SSE(isinf(SSE)) = NaN; % Inf --> NaN
EBR = reshape(mean(SSE,[1 2],"omitnan"),[size_c_hat(end),1]); % Empirical Bayes' Risk vector
end