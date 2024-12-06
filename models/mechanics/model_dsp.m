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
    end
    methods
        function obj = model_dsp()
        end
        function obj = solve(obj,data_in)
            assert(isfield(data_in,'dsp_fcn'))
            obj.dsp_fcn = data_in.dsp_fcn;
            obj.data_out.dsp_fcn = data_in.dsp_fcn;
        end
        function vm = get_velocities(obj,xs,zs,times)
            % This function was designed to work with a 2D grid points (X,Z)
            Nz = length(zs);
            Nx = length(xs);
            Nt = length(times);

            % generate grid points
            [X,Z] = meshgrid(xs,zs);

            % reshape into vectors
            X_c = reshape(X,[],1);
            Y_c = zeros(size(X_c));
            Z_c = reshape(Z,[],1);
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