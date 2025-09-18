% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
%

classdef model_DispersionMax < model_DispersionCurve
    % model that calculates the dispersion curve from a kspace velocity
    % matrix using maximum magnitude approach
    %
    %
    properties
        c_max (1,1) double {mustBeNonnegative} % max realistic phase velocity that is considered
    end
    methods
        function obj = model_DispersionMax(voltage_ratio_threshold,c_max)
            arguments
                voltage_ratio_threshold = 0.15
                c_max = 10
            end
            % call model_DispersionCurve constructor
            obj@model_DispersionCurve(voltage_ratio_threshold)

            obj.c_max = c_max;
        end
    end
    methods(Access=protected)
        function [k_f, vmax] = computeDispersion(obj, V, f, k)
            % filter to phase velocities less than c_max
            C = f ./ k';
            valid = (abs(C) <= obj.c_max);
            V(~valid) = -Inf;

            % compute max magnitude in each column (inf-norm)
            [vmax,max_ids] = max(V,[],1);
            k_f = k(max_ids);
        end
    end
end