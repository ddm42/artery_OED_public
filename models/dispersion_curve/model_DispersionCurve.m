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
    properties
        p % p-norm to find max
    end
    methods
        function obj = model_DispersionCurve(p)
            obj.p = p;
        end
        function obj = solve(obj,data_in)
            assert(isfield(data_in,'vm_kspace'))
            assert(isfield(data_in,'f_ls')) % cycles/s
            assert(isfield(data_in,'k_ls')) % cycles/m
            V = data_in.vm_kspace;
            f = data_in.f_ls;
            f = reshape(f,1,[]);
            k = data_in.k_ls;
            k = reshape(k,1,[]);

            vmax = vecnorm(V,obj.p,1);
            R = (V./vmax).^obj.p;
            k_f = (k*R)./sum(R,1);
            obj.data_out.c_dispersion = f./k_f;
            obj.data_out.f_ls = f;
        end
        function visualize_dispersion_curve(obj)
            plot(obj.data_out.f_ls,obj.data_out.c_dispersion)
            xlabel("frequency (cycles/s)")
            ylabel("wavespeed (m/s)")
        end
    end
end




















