function opt_crt_vec = OptCrtEBR(m_hat,prior_samples)
% Inputs
% - m_hat - size(m_hat) = [N_priorSamples,N_scattererSamples,N_experimentalParams]

prior_samples = reshape(prior_samples,[],1);
diff = m_hat-prior_samples;
[N1,N2,~] = size(diff);
opt_crt_vec = (pagenorm(diff,"fro").^2)/N1/N2; % vector
end