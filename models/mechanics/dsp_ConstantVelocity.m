% dsp_class
%
% displacement class - defines a displacement function of time for 
% a set of initial positions
%
% defines a method "displace"
%   input:  X - initial positions
%           t - current time
%   output: u - displacement (same dimensions as X)
% 

classdef dsp_ConstantVelocity < dsp_ParentClass
    % outputs z-displacement(depth) from constant velocity in z-direction.
    % Assumed 0-displacement at t=0.
    properties
        v (1,1) {mustBeNumeric} % speed in depth direction
    end
    methods
        function obj = dsp_ConstantVelocity(v)
            obj.v = v;
        end
        function u = displace(obj,X,t)
            u = zeros(size(X,1),3);
            u(:,3) = ones(size(X,1),1)*obj.v*t;
        end
    end
end