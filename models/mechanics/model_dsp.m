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
    end
    methods (Access=protected)
        function obj = doSolve(obj,data_in)
            assert(isfield(data_in,'dsp_fcn'))
            obj.dsp_fcn = data_in.dsp_fcn;
            obj.data_out.dsp_fcn = data_in.dsp_fcn;
        end
    end
    methods (Access=public)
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
        function vm = visualize_velocities(obj,xs,zs,ts,delay,flip_sign_bool)
            vm = obj.get_velocities(xs,zs,ts,flip_sign_bool);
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