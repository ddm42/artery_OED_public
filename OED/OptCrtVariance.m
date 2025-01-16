function opt_crt_vec = OptCrtVariance(m_hat,prior_samples)
% Inputs
% - m_hat - size(m_hat) = [N_priorSamples,N_scattererSamples,N_experimentalParams]

m_bar = mean(m_hat,2);
diff = m_hat-m_bar;
opt_crt_vec = pagenorm(diff,"fro").^2; % vector
end