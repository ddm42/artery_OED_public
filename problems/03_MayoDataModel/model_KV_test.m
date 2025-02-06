% testing the derivatives using finite differences

addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

% f_ls = 1:1:6;
f_ls = 100:100:600;
Nl = length(f_ls);
model = model_KV_DispersionCurve(f_ls');
mu1 = 10; % Pa
mu2 = 1; % Pa*s
mu = [mu1;mu2];
Ni = length(mu);
[F,G,H] = model.solve4estimation(mu);

% defining eps
eps = 1e-5;
e1 = [1;0];
e2 = [0;1];

% Gradient FD check
F_h = zeros(size(G));
F_h(:,1) = model.solve4estimation(mu+eps*e1);
F_h(:,2)  = model.solve4estimation(mu+eps*e2);
deltaF = (F_h-F);
G_h = deltaF/eps;
G_err = norm(G_h-G,"fro");

% Hessian FD check
f = @(x) model.solve4estimation(x);
ek = eye(2);
G_h = zeros(Nl,Ni);
H_h = zeros(Nl,Ni,Ni);
for i = 1:Ni
    for j = 1:Ni
        H_h(:,i,j) = (f(mu+eps*ek(:,j)+eps*ek(:,i))-f(mu+eps*ek(:,j))-f(mu+eps*ek(:,i))+f(mu))./(eps^2);
    end
end
H_err = norm(H_h-H,"fro");

%% Testing nargout functionality
mu = [2;2];

% test nargout with breakpoints
A = model.solve4estimation(mu);
[A,B] = model.solve4estimation(mu);
[A,B,C] = model.solve4estimation(mu);



















