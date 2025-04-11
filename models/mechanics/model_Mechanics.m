% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   input:  input - generic input argument (ideally receives one argument)
%   output: output - generic output argument (ideally returns one output)
% 

classdef (Abstract) model_Mechanics < model_ParentClass
    % mechanics model that creates a displacement function from some
    % inputs. This was written to be compatible with a MOOSE FEM model that
    % requires some inputs to run a simulation and outputs a displacement
    % function that can be interpolated. Packaging the input file, running
    % the MOOSE app, and the interface with interacting with the mesh would
    % all be included in a subclass of model_Mechanics. But right now, it
    % is just a stand-in that outputs one of the dsp_ParentClass objects,
    % which represent displacement functions.
    methods (Abstract)
        solve(obj,data_in)
    end
    methods 
        function vm = get_velocities(obj,xs,zs,ts,flip_sign_bool)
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
                u_i = obj.data_out.dsp_fcn.displace(positions,ts(i));
                u_i = reshape(u_i(:,3),[Nz,Nx]);
                if (i~=Nt)
                    vm(:,:,i) = (u_i_ahead-u_i)/(ts(i+1)-ts(i));
                end
            end

            % if flip_sign_bool
            if flip_sign_bool
                vm = -vm;
            end
        end
    end
end