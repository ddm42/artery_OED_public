% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   input:  input - generic input argument (ideally receives one argument)
%   output: output - generic output argument (ideally returns one output)
% 

classdef model_MayoData_fullwave < model_MayoData
    % mechanics model that outputs a dsp_fcn object (subclass of
    % dsp_ParentClass) that can displace scatterers based on Mayo Clinic 
    % simulated motion data. 
    properties
        ARFx % [meters] - acoustic radiation force (ARF) focal center lateral perturbation
            % because the motion data is mirrored, it is assumed the focal
            % center was originally at x=0.
    end
    properties (Dependent)
        xs_fullwave
    end
    methods
        function obj = model_MayoData_fullwave(xs,ts,ARFx)
            arguments
                xs {mustBeVector} % [m]
                ts {mustBeVector} % [s]
                ARFx {mustBeScalarOrEmpty} = 0 % [m]
            end

            % make sure xs becomes row vector
            if iscolumn(xs)
                reshape(xs,1,[])
            end
            % call dsp_MayoData constructor
            obj@model_MayoData(xs,ts)

            obj.ARFx = ARFx;
        end
        function xs_fw = get.xs_fullwave(obj)
            % Make sure xs are uniform and include 0
            assert(isuniform(obj.xs))
            assert(0 == obj.xs(1))

            xs_mirror = flip(obj.xs);
            xs_fw = [-xs_mirror(1:end-1),obj.xs];
        end
    end
    methods (Access=protected)
        function obj = doSolve(obj,data_in)
            assert(isfield(data_in,'V'))
            V = data_in.V;
            [Nx_halfwave,Nt] = size(V);

            % Make sure xs are uniform and include 0
            assert(isuniform(obj.xs))
            assert(0 == obj.xs(1))

            % calculate dts vector
            ts_temp = obj.ts;
            ts_temp(end+1) = 2*ts_temp(end)-ts_temp(end-1);
            dts = ts_temp(2:end)-ts_temp(1:end-1);
            dts = reshape(dts,1,[]);
            
            % integrate V(x,t) over time to find U(x,t)
            U_halfwave = zeros(Nx_halfwave,Nt+1);
            for i = 1:Nt
                U_halfwave(:,i+1) = U_halfwave(:,i) + V(:,i)*dts(i);
            end

            % mirror U to make full wave matrix
            U = [flip(U_halfwave,1) ; U_halfwave(2:end,:)];

            % output a displacement function
            obj.data_out.dsp_fcn = dsp_MayoData(obj.xs_fullwave+obj.ARFx,ts_temp,U);
        end
    end
end