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
        xc_min (1,1) {mustBeNumeric} % minimum of the physical element centers. (x-component)
        xc_max (1,1) {mustBeNumeric}
        yc_min (1,1) {mustBeNumeric} % minimum of the physical element centers. (y-component)
        yc_max (1,1) {mustBeNumeric}
        zc_min (1,1) {mustBeNumeric} % minimum of the physical element centers. (z-component)
        zc_max (1,1) {mustBeNumeric}
        dx (1,1) {mustBeNumeric} % distance between centers of physical elements 0 and 1
        dy (1,1) {mustBeNumeric}
        dz (1,1) {mustBeNumeric}
    end
    methods
        function obj = TransducerAperture(Th)
            obj.Th = Th; % transducer pointer from field-II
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
        end
    end
end