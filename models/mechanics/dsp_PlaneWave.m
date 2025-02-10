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

classdef dsp_PlaneWave < dsp_ParentClass
    % outputs z-displacement(depth) in the shape of a spherical wave that
    % begins at Xc and propagates outward
    %
    % Equation: u = -u_0*sin(k(x^T*d - w*t + varphi)
    properties
        w (1,1) = 1 % rad/s
        k (1,1) = 1 % rad/m
        phi (1,1) = 0 % rad - angle of plane wave travel in x-z plane. CCW+, x-axis=0
        varphi (1,1) = 0 % rad - phase angle
        u_0 (1,1) {mustBeNumeric} = 1 % displacement amplitude
    end
    properties (Dependent)
        d % directional unit vector, defining direction of plane wave
    end
    methods
        function obj = dsp_PlaneWave(w,k,phi,u_0,varphi)
            obj.w = w;
            obj.k = k;
            obj.phi = phi;
            obj.varphi = varphi;
            obj.u_0 = u_0;
        end
        function d = get.d(obj)
            d = [cos(obj.phi);0;sin(obj.phi)];
        end
        function u = displace(obj,X,t)
            % initialize u
            u = zeros(size(X,1),3);

            % calculate u
            thetas = obj.k*X*obj.d - obj.w*t + obj.varphi;
            u(:,3) = -obj.u_0*sin(thetas);
        end
    end
end