% TransducerAperture
%
% transducer aperture wrapper class - wraps a field-II transducer pointer
% to make geometric attributes more accessible
%
% properties
%   Th - pointer to field_II transducer aperture
%   
% 
classdef TransducerAperture
    % wraps transducer with RECTANGULAR elements
    properties
        Th
        no_ele (1,1) {mustBePositive,mustBeInteger} = 1 % number of physical elements
        no_math_ele (1,1) {mustBePositive,mustBeInteger} = 1 % number of mathematical elements in each physical element
        xc_min (1,1) {mustBeNumeric} % minimum of the physical element centers. (x-component)
        xc_max (1,1) {mustBeNumeric}
        yc_min (1,1) {mustBeNumeric} % minimum of the physical element centers. (y-component)
        yc_max (1,1) {mustBeNumeric}
        zc_min (1,1) {mustBeNumeric} % minimum of the physical element centers. (z-component)
        zc_max (1,1) {mustBeNumeric}
        dx (1,1) {mustBeNumeric} % distance between centers of physical elements 0 and 1
        dy (1,1) {mustBeNumeric}
        dz (1,1) {mustBeNumeric}

        % need to call "set_excitation"
        impulse_response % impulse response function
        excitation % excitation function
        fc % transducer's center frequency
    end
    properties (Dependent)
        xs
        ys
        zs
    end
    methods
        function xs = get.xs(obj)
            xs = obj.xc_min:obj.dx:obj.xc_max;
        end
        function ys = get.ys(obj)
            ys = obj.yc_min:obj.dy:obj.yc_max;
        end
        function zs = get.zs(obj)
            zs = obj.zc_min:obj.dz:obj.zc_max;
        end
        function obj = TransducerAperture(varargin)
            narginchk(0,1)
            switch nargin
                case 0 
                case 1
                    obj.Th = varargin{1}; % transducer pointer from field-II
                    data = xdc_get(obj.Th,'rect'); % extracting info aboput Th
                    assert(size(data,1)==26,'In TransducerAperture: xdc_get(Th,rect) did not return 26 rows.\n')

                    obj.no_ele = max(data(1,:))+1; % number of elements in Th
                    
                    % extracting the unique center coordinates of each physical
                    % element AND sorting them in ascending order.
                    x_s = unique(data(24, :));
                    y_s = unique(data(25, :));
                    z_s = unique(data(26, :));
                    obj.xc_min = x_s(1);
                    obj.xc_max = x_s(end);
                    obj.yc_min = y_s(1);
                    obj.yc_max = y_s(end);
                    obj.zc_min = z_s(1);
                    obj.zc_max = z_s(end);
                    obj.dx = x_s(min([2 size(x_s,2)]))-x_s(1);
                    obj.dy = y_s(min([2 size(y_s,2)]))-y_s(1);
                    obj.dz = z_s(min([2 size(z_s,2)]))-z_s(1);
        
                    % extracting the number of mathematical elements
                    % assumes each physical element is divided equally
                    obj.no_math_ele = max(data(2, :))+1;
            end
        end
        function obj = set_impulse_response(obj,f0,fs)
            obj.fc = f0;
            % Create impulse responses
            obj.impulse_response=sin(2*pi*f0*(0:1/fs:2/f0));
            obj.impulse_response=obj.impulse_response.*...
                hanning(max(size(obj.impulse_response)))';
            % Set emission impulse response
            xdc_impulse (obj.Th, obj.impulse_response);
        end
        function obj = set_excitation_and_impulse(obj,f0,fs)
            obj.fc = f0;
            % Create impulse responses
            obj.impulse_response=sin(2*pi*f0*(0:1/fs:2/f0));
            obj.impulse_response=obj.impulse_response.*...
                hanning(max(size(obj.impulse_response)))';
            % Set emission impulse response
            xdc_impulse (obj.Th, obj.impulse_response); 

            % Create excitation function
            obj.excitation = sin(2*pi*f0*(0:1/fs:2/f0));
            % Set emission excitation
            xdc_excitation (obj.Th, obj.excitation); 
        end
    end
end