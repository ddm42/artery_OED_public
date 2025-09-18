% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
% 

classdef (Abstract) model_DispersionCurve < model_ParentClass
    % Abstract base class for dispersion curve calculation models
    % Contains common functionality for processing kspace velocity matrices
    %
    % Note: Designed to work with one Quadrant from FFT_model. Should make
    % new class if working with all 4 quadrants.
    properties
        voltage_ratio_threshold (1,1) double {mustBeNonnegative} % [fraction] threshold for cutoff mask
    end
    methods 
        function obj = model_DispersionCurve(voltage_ratio_threshold)
            arguments
                voltage_ratio_threshold = 0.15
            end

            obj.voltage_ratio_threshold = voltage_ratio_threshold;
        end
    end
    methods (Abstract, Access=protected)
        [k_f, c_mask] = computeDispersion(obj, V, f, k)
    end
    methods(Access=protected)
        function obj = doSolve(obj,data_in)
            assert(isfield(data_in,'vm_kspace'))
            assert(isfield(data_in,'f_ls')) % cycles/s
            assert(isfield(data_in,'k_ls')) % cycles/m
            V = data_in.vm_kspace;
            f = abs(data_in.f_ls);
            f = reshape(f,1,[]);
            k = abs(data_in.k_ls);
            k = reshape(k,1,[]);

            % Call subclass-specific dispersion computation
            [k_f, vmax] = obj.computeDispersion(V, f, k);

            % Common post-processing
            obj.data_out.c_dispersion = NaN(size(f));

            % filter frequencies without adequate signal
            vMAX = max(V(:));
            RdB = db(vmax./vMAX,"voltage");
            voltage_threshold_dB = db(obj.voltage_ratio_threshold,"voltage");
            c_mask = RdB >= voltage_threshold_dB;

            % Output frequencies and wavenumbers (no additional flipping needed -
            % FFT model already handles appropriate signs based on QuadrantFilter)
            obj.data_out.f_ls = f;
            obj.data_out.k_f = k_f;

            % Calculate phase velocity (no sign flipping needed)
            c = f./k_f;
            obj.data_out.c_dispersion(c_mask) = c(c_mask);

        end
    end
    methods
        function visualize_dispersion_curve(obj)
            plot(obj.data_out.f_ls,obj.data_out.c_dispersion)
            xlabel("frequency (Hz)") % cycles/sec
            ylabel("phase velocity (m/s)")
        end
    end
end




















