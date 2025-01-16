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
classdef dsp_ElasticBar < dsp_ParentClass
    % outputs z-displacement(depth) from elastic bar subject to a vertical ramped load
    properties
        E (1,1) {mustBeNumeric} % Elastic Modulus
        estimationFieldName = "E"
    end
    methods
        function obj = dsp_ElasticBar(E)
            obj.E = E;
        end
        function u = displace(obj,X,t)
            % u(X,t) = Z*t/E
            u = zeros(size(X,1),3);
            u(:,3) = X(:,3)*t/obj.E;
        end
        function v = compute_v(obj,X,Z,ts)
            % F(m) = v(X,t) = du/dt = -Z/E
            Nt = length(ts);
            b = ones(1,1,Nt);
            v = -b.*Z./obj.E;
        end
        function v_m = compute_v_m(obj,X,Z,ts)
            % F'(m) = dF/dE = Z/(E^2)
            Nt = length(ts);
            b = ones(1,1,Nt);
            v_m = -b.*Z./(obj.E^2).*(-1);
        end
        function v_mm = compute_v_mm(obj,X,Z,ts)
            % F''(m) = -2*Z/(E^3)
            Nt = length(ts);
            b = ones(1,1,Nt);
            v_mm = -b.*2.*Z./(obj.E^3);
        end
    end
end