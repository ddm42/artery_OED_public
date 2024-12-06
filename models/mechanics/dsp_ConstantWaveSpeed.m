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

classdef dsp_ConstantWaveSpeed < dsp_ParentClass
    % outputs z-displacement(depth) from constant wave speed of waves with
    % different frequencies.
    properties
        c_shear (1,1) {mustBeNumeric} % shear wave speed (range: [1,30] m/s)
        fw {mustBeNumeric} % [cycles/s] wave frequencies
        w {mustBeNumeric} % [rad/s] wave frequencies
        k {mustBeNumeric} % [rad/m] angular wavenumbers
        fk {mustBeNumeric} % [cycles/m] spectroscopic wavenumers (1/wavelength)
        N_f (1,1) {mustBeNumeric} % number frequencies
        max_displacement (1,1) {mustBeNumeric} % maximum possible displacement
        Xc (1,3) {mustBeNumeric} = [0 0 0] % wave center
        travel_bool {mustBeNumericOrLogical} = 1 % see where used
    end
    methods
        function obj = dsp_ConstantWaveSpeed(c_shear,Xc,frequencies,max_displacement,varargin)
            narginchk(4,5)

            obj.c_shear = c_shear;
            obj.Xc = Xc; % ONLY Xc(1,1) matters
            obj.fw = reshape(frequencies,1,[]); % [cycles/s]
            obj.w = 2*pi*obj.fw; % [rad/s]
            obj.k = obj.w/obj.c_shear; % [rad/m]
            obj.N_f = length(obj.fw);
            obj.max_displacement = max_displacement;

            % wave travels by default
            switch nargin
                case 4
                case 5
                    obj.travel_bool = varargin{1};
            end
        end
        function u = displace(obj,X,t)
            % initialize displacement matrix
            u = zeros(size(X,1),3);

            % distance from wave center (x-axis)
            d = obj.Xc(1,1)-X(:,1);
                        
            % efficient method for calculating
            %   u_i = sum_j[sin(k_j*d_i + w_j*t)]
            thetas_mtx = d*obj.k+obj.w*t;
            A = sin(thetas_mtx);
%             A = abs(A); % eliminating destructive interference
            u(:,3) = sum(A,2);

            % limit the displacement
            u(:,3) = u(:,3)/obj.N_f*obj.max_displacement;

            % if you want the waves to travel from a central point
            if obj.travel_bool
                d_abs = abs(obj.Xc(1,1)-X(:,1));
                outside_idx = d_abs > obj.c_shear*t;
                u(outside_idx,3) = 0;
            end
        end
    end
end