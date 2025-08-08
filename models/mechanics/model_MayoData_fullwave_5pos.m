% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   input:  input - generic input argument (ideally receives one argument)
%   output: output - generic output argument (ideally returns one output)
% 

classdef model_MayoData_fullwave_5pos < model_MayoData
    % mechanics model that outputs a dsp_fcn object (subclass of
    % dsp_ParentClass) that can displace scatterers based on Mayo Clinic 
    % simulated motion data. 
    properties
        ARFx % [meters] - acoustic radiation force (ARF) focal center lateral perturbation
        ARFz % [m] - acoustic radiation force (ARF) focal center depth perturbation
                % +z=down, -z=up
        zs % [m] - vector of z-coordinates corresponding to [rows/columns/layers] of V.
            % Now: size(V) = [Nx,Nt,Nz]
    end
    properties (Dependent)
        xs_fullwave
    end
    methods
        function obj = model_MayoData_fullwave_5pos(xs,ts,zs,ARFx,ARFz)
            arguments
                xs {mustBeVector} % [m]
                ts {mustBeVector} % [s]
                zs {mustBeVector} % [m]
                ARFx {mustBeScalarOrEmpty} = 0 % [m]
                ARFz {mustBeScalarOrEmpty} = 0 % [m]
            end

            % make sure xs becomes row vector
            if iscolumn(xs)
                reshape(xs,1,[])
            end
            % call dsp_MayoData constructor
            obj@model_MayoData(xs,ts)

            obj.zs = zs;
            obj.ARFx = ARFx;
            obj.ARFz = ARFz;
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
            [Nx_halfwave,Nt,Nz] = size(V);

            % Make sure xs are uniform and include 0
            assert(isuniform(obj.xs))
            assert(0 == obj.xs(1))

            % Make sure zs are uniform
            assert(isuniform(obj.zs))

            % calculate dts vector
            ts_temp = obj.ts;
            ts_temp(end+1) = 2*ts_temp(end)-ts_temp(end-1);
            dts = ts_temp(2:end)-ts_temp(1:end-1);
            dts = reshape(dts,1,[]);
            
            % integrate V(x,t,z) over time to find U(x,t,z)
            U_halfwave = zeros(Nx_halfwave,Nt+1,Nz);
            for i = 1:Nt
                U_halfwave(:,i+1,:) = U_halfwave(:,i,:) + V(:,i,:)*dts(i);
            end

            % interpolate along z dimension
            U_halfwave = squeeze(interp1(obj.zs,permute(U_halfwave,[3,1,2]),-obj.ARFz));
            assert(~sum(isnan(U_halfwave),'all'));

            % mirror U to make full wave matrix
            U = [flip(U_halfwave,1) ; U_halfwave(2:end,:)];

            % output a displacement function
            obj.data_out.dsp_fcn = dsp_MayoData(obj.xs_fullwave+obj.ARFx,ts_temp,U);
        end
    end
end