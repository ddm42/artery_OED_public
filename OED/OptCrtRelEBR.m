function rEBR = OptCrtRelEBR(c_hat,c)
% Bayes' Risk using Relative Squared Error Loss Function
% Inputs
%
% - c_hat - size(c_hat) = [:,...,:, N_priorSamples,N_scattererSamples,N_experimentalParams]
% - c - size(c) = [:,...,:, N_priorSamples]

c_dims = length(size(c))-1; % number of extra dimensions
E = c_hat-c; % error
SE = E.^2; % squared error
SSE = squeeze(sum(SE,1:c_dims)); 

Sc = c.^2; % squared c
SSc = squeeze(sum(Sc,1:c_dims)); 
assert(isrow(SSc))
SSc = SSc';

rSSE = SSE./SSc;
rEBR = squeeze(mean(rSSE,[1 2])); % relative Empirical Bayes' Risk vector
end