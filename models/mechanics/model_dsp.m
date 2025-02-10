% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   input:  input - generic input argument (ideally receives one argument)
%   output: output - generic output argument (ideally returns one output)
% 

classdef model_dsp < model_Mechanics
    % mechanics model that outputs the provided dsp_fcn object (subclass of
    % dsp_ParentClass) when calling solve. This allows me to define my own
    % displacement functions.
    properties
        dsp_fcn dsp_ParentClass = dsp_ConstantVelocity(1)

        % for use with solve4estimation
        X % meshgrid
        Z % meshgrid
        ts % times
    end
    methods
        function obj = model_dsp()
        end
        function obj = solve(obj,data_in)
            assert(isfield(data_in,'dsp_fcn'))
            obj.dsp_fcn = data_in.dsp_fcn;
            obj.data_out.dsp_fcn = data_in.dsp_fcn;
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
        function vm = get_velocities(obj,xs,zs,ts)
            % ts is now the times associated with vm.
            if length(ts) < 1
                error('length(ts) < 1.')
            elseif length(ts) == 1
                dt = 8e-4; % arbitrary default value
                ts(end+1) = ts(end)+dt;
            else
                ts(end+1) = 2*ts(end)-ts(end-1);
            end

            % This function was designed to work with a 2D grid points (X,Z)
            Nz = length(zs);
            Nx = length(xs);
            Nt = length(ts);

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
                u_i = obj.dsp_fcn.displace(positions,ts(i));
                u_i = reshape(u_i(:,3),[Nz,Nx]);
                if (i~=Nt)
                    vm(:,:,i) = (u_i_ahead-u_i)/(ts(i+1)-ts(i));
                end
            end
        end
        function vm = visualize_velocities(obj,xs,zs,ts,delay)
            vm = obj.get_velocities(xs,zs,ts);
            Nt = size(vm,3);

            % make plot
            for i = 1:Nt
                imagesc(xs,zs,vm(:,:,i)); % negative velocities 
                set(gca, 'YDir', 'reverse')
                xlabel('x-position along transducer (m)')
                ylabel('z-depth from transducer (m)')
                title(sprintf('theoretical velocity: time=%.2e',ts(i)));
                clrbr = colorbar;
                clrbr.Label.String = 'velocity (m/s)';
                pause(delay);
            end
            
        end
    end
end