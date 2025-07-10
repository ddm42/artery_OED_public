% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
% 

classdef model_DispersionDifferentiable < model_ParentClass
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
        voltage_ratio_threshold = 0.5; % threshold for cutoff mask
        flip_frequencies = 0 % multiply frequencies by -1
        flip_dispersion = 0 % multiply phase velocities by -1
    end
    methods(Access = protected)
        function obj = doSolve(obj,data_in)
            assert(isfield(data_in,'vm_kspace'))
            assert(isfield(data_in,'f_ls')) % cycles/s
            assert(isfield(data_in,'k_ls')) % cycles/m
            V = data_in.vm_kspace;
            f = data_in.f_ls;
            f = reshape(f,1,[]);
            k = data_in.k_ls;
            k = reshape(k,1,[]);

            % compute p and q
            [N_m,~] = size(V);
            p = log(N_m)/log(1+obj.E_UB);
            q = log(obj.W_max)/log(obj.R_ref);
            
            % compute max magnitude in each column (inf-norm)
            v_hat = vecnorm(V,p,1); 

            % compute weights
            R = V./v_hat;
            W = R.^q;

            % compute weighted average
            k_f = (k*W)./sum(W,1);

            % filter frequencies without adequate signal
            obj.voltage_ratio_threshold = 0.5; % spectrum magnitude ratio threshold
            vMAX = max(V(:));
            RdB = db(v_hat./vMAX,"voltage");
            voltage_threshold_dB = db(obj.voltage_ratio_threshold,"voltage");
            c_mask = RdB >= voltage_threshold_dB;
            obj.data_out.c_dispersion = zeros(size(f));

            % flip frequencies
            if obj.flip_frequencies
                obj.data_out.f_ls = -f;
            else
                obj.data_out.f_ls = f;
            end
            
            % flip dispersion curves
            if obj.flip_dispersion
                c = -f./k_f;
            else
                c = f./k_f;
            end
            obj.data_out.c_dispersion(c_mask) = c(c_mask);
            obj.data_out.c_mask = c_mask;
            obj.data_out.p = p;
            obj.data_out.q = q;
        end
    end
    methods
        function obj = model_DispersionDifferentiable()
        end
        function visualize_dispersion_curve(obj,mag_bool_plot)
            arguments
                obj 
                mag_bool_plot = 0 % choose to make all frequencies and phase velocities positive
            end
            if mag_bool_plot
                plot(abs(obj.data_out.f_ls(obj.data_out.c_mask)),abs(obj.data_out.c_dispersion(obj.data_out.c_mask)))
                xlabel("frequency magnitude (Hz)") % cycles/sec
                ylabel("phase velocity magnitude (m/s)")
            else
                plot(obj.data_out.f_ls(obj.data_out.c_mask),obj.data_out.c_dispersion(obj.data_out.c_mask))
                xlabel("frequency (Hz)") % cycles/sec
                ylabel("phase velocity (m/s)")
            end
        end
    end
end




















