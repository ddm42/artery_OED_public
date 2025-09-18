% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
% 

classdef model_easyFFT < model_FFT
    % model that performs FFT on the 3D velocity array returned by the
    % autocorrelation model.
    properties
        x_pad_factor % zero padding factor used to increase spectrum resolution
        t_pad_factor % zero padding factor used to increase spectrum resolution
    end
    methods
        function obj = model_easyFFT(z_min,z_max,x_pad_factor,t_pad_factor,QuadrantFilter)
            arguments
                z_min
                z_max
                x_pad_factor
                t_pad_factor
                QuadrantFilter = 0
            end
            % call model_FFT constructor
            obj@model_FFT(z_min,z_max,QuadrantFilter)

            % initialize properties
            obj.x_pad_factor = x_pad_factor;
            obj.t_pad_factor = t_pad_factor;
        end
    end
    methods
        function [vm_kspace,k_ls,f_ls,fs_t,fs_x] = computeFFT2(obj,data_in)

            % Perform 2D FFT
            assert(length(data_in.atcr_ts)>1);
            dt = data_in.atcr_ts(2)-data_in.atcr_ts(1);
            fs_t = 1/dt; % [samples/s]

            assert(length(data_in.atcr_xs)>1);
            dx = data_in.atcr_xs(2)-data_in.atcr_xs(1);
            fs_x = 1/dx; % [samples/m]

            % zero-padding
            [M,N] = size(obj.data_out.vm_spacetime);
            M_desired = obj.x_pad_factor*M;
            N_desired = obj.t_pad_factor*N;
            
            [vm_kspace,k_ls,f_ls] = easyFFT2(obj.data_out.vm_spacetime,fs_x,fs_t,M_desired,N_desired);
                % f_ls [cycles/s] ; k_ls [cycles/m]
        end
    end
end