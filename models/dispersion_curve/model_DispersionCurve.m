% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
% 

classdef model_DispersionCurve < model_ParentClass
    % model that calculates the dispersion curve from a kspace velocity
    % matrix 
    %
    %
    properties
        voltage_ratio_threshold = 0.15; % [fraction] threshold for cutoff mask
        flip_frequencies = 0 % multiply frequencies by -1
        flip_dispersion = 0 % multiply phase velocities by -1
        c_max = 10 % max realistic phase velocity that is considered
    end
    methods(Access=protected)
        function obj = doSolve(obj,data_in)
            assert(isfield(data_in,'vm_kspace'))
            assert(isfield(data_in,'f_ls')) % cycles/s
            assert(isfield(data_in,'k_ls')) % cycles/m
            V = data_in.vm_kspace;
            f = data_in.f_ls;
            f = reshape(f,1,[]);
            k = data_in.k_ls;
            k = reshape(k,1,[]);

            % filter to phase velocities less than c_max
            C = f ./ k';  
            valid = (C <= obj.c_max);
            V(~valid) = -Inf;
            
            % compute max magnitude in each column (inf-norm)
            [vmax,max_ids] = max(V,[],1);
            k_f = k(max_ids);

            % filter frequencies without adequate signal
            vMAX = max(V(:));
            RdB = db(vmax./vMAX,"voltage");
            voltage_threshold_dB = db(obj.voltage_ratio_threshold,"voltage");
            c_mask = RdB >= voltage_threshold_dB;
            obj.data_out.c_dispersion = NaN(size(f));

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
            
        end
    end
    methods
        function obj = model_DispersionCurve()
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




















