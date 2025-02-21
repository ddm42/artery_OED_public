% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   input:  input - generic input argument (ideally receives one argument)
%   output: output - generic output argument (ideally returns one output)
% 

classdef model_MayoData < model_Mechanics
    % mechanics model that outputs a dsp_fcn object (subclass of
    % dsp_ParentClass) that can displace scatterers based on Mayo Clinic 
    % simulated motion data. 
    properties
        xs % vector of x-coordinates corresponding to rows of V.
            % keep the dx between rows the same, but you can
            % use this variable to shift where the transducer is relative
            % to the Field II ROI.
        ts % vector of time values corresponding to columns of V
    end
    methods
        function obj = model_MayoData(xs,ts)
            obj.xs = xs;
            obj.ts = ts;
        end
        function obj = solve(obj,data_in)
            assert(isfield(data_in,'V'))
            V = data_in.V;
            [Nx,Nt] = size(V);

            % calculate dts vector
            ts_temp = obj.ts;
            ts_temp(end+1) = 2*ts_temp(end)-ts_temp(end-1);
            dts = ts_temp(2:end)-ts_temp(1:end-1);
            dts = reshape(dts,1,[]);
            
            % integrate V(x,t) over time to find U(x,t)
            U = zeros(Nx,Nt+1);
            for i = 1:Nt
                U(:,i+1) = U(:,i) + V(:,i)*dts(i);
            end

            % output a displacement function
            obj.data_out.dsp_fcn = dsp_MayoData(obj.xs,ts_temp,U);
        end
        function [F,F_m,F_mm] = solve4estimation(obj,m)
            % Ask the dsp_fcn which fieldName is the material property
            % (estimation problem variable)
            matPropName = obj.dsp_fcn.estimationFieldName;
            obj.dsp_fcn.(matPropName) = m;
            
            % get the function values for every pixel at every time step
            % (to match the experimental data's shape)
            F = obj.dsp_fcn.compute_v(obj.X,obj.Z,obj.ts);
            F_m = obj.dsp_fcn.compute_v_m(obj.X,obj.Z,obj.ts);
            F_mm = obj.dsp_fcn.compute_v_mm(obj.X,obj.Z,obj.ts);

        end
        function vm = get_velocities(obj,xs,zs,times)
            % This function was designed to work with a 2D grid points (X,Z)
            Nz = length(zs);
            Nx = length(xs);
            Nt = length(times);

            % generate grid points
            [Xgrid,Zgrid] = meshgrid(xs,zs);

            % reshape into vectors
            X_c = reshape(Xgrid,[],1);
            Y_c = zeros(size(X_c));
            Z_c = reshape(Zgrid,[],1);
            positions = [X_c,Y_c,Z_c];

            % get forward difference velocity approximations
            vm = zeros(Nz,Nx,Nt-1);
            u_i = zeros(Nz,Nx);
            for i = Nt:-1:1
                u_i_ahead = u_i;
                u_i = obj.dsp_fcn.displace(positions,times(i));
                u_i = reshape(u_i(:,3),[Nz,Nx]);
                if (i~=Nt)
                    vm(:,:,i) = (u_i_ahead-u_i)/(times(i+1)-times(i));
                end
            end
        end
    end
end