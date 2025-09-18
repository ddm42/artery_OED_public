% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
% 

classdef model_DispersionDifferentiable < model_DispersionCurve
    % model that calculates the dispersion curve from a kspace velocity
    % matrix (in a differentiable way)
    %
    % Equations:    m = wavenumber index;   n = frequency index
    %   v_hat(n) = ||V(:,n)||_p        (estimated v_max)
    %   R(m,n) = V(m,n)/v_hat(n)        (ratio with max)
    %   W(m,n) = R(m,n)^q               (weight matrix)
    %   k_hat(n) = sum_m[W(m,n)*k(m)]/sum_m[W(m,n)]         (weighted sum
    %                   of wavenumbers, to estimate wavenumber associated 
    %                   with each frequency)
    %   c(n) = f(n)/k_hat(n)            (phase velocity estimate)
    %   
    %
    % Properties:
    %   
    %   Goal: E_UB >= ||v_max(n)-v_hat(n)||/||v_max(n)||    
    %       where: v_max(n) = max_m[V(m,n)]
    %   Requirement: p >= log(N_m)/log(1+E_UB)
    %       
    %   Goal: W_max >= W(m,n) when R(m,n)=R_ref
    %   Requirement: q >= log(W_max)/log(R_ref)
    %
    properties
        E_UB = .0001; % v_max relative error upper bound
        R_ref = 0.99; % reference ratio between another velocity and the max velocity
        W_max = 0.001; % associated weight for velocity of ratio R_ref
    end
    methods(Access = protected)
        function [k_f, vmax] = computeDispersion(obj, V, f, k)
            % compute p and q
            [N_m,~] = size(V);
            p = log(N_m)/log(1+obj.E_UB);
            q = log(obj.W_max)/log(obj.R_ref);

            % compute max magnitude in each column (inf-norm)
            vmax = vecnorm(V,p,1);

            % compute weights
            R = V./vmax;
            W = R.^q;

            % compute weighted average
            k_f = (k*W)./sum(W,1);

            % Store additional outputs specific to this method
            obj.data_out.p = p;
            obj.data_out.q = q;
        end
    end
end




















