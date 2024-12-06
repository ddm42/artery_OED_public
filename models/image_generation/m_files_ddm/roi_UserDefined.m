% roi_class
%
% region of interest class - defines the object of interest in the field 
% of view in the ultrasound image
%
% defines a method "create"
%   input:  
%   output: positions - initial positions of scatterers [nx3]
%           amplitudes - amplitudes of each scatterer [nx1]
% 

classdef roi_UserDefined < roi_ParentClass
    % creates UserDefined Point Scatterers
    properties
        positions
        amplitudes
        N (1,1) {mustBeInteger} = 100
        %dimensions of FoV
        xmin (1,1) {mustBeNumeric}
        xmax (1,1) {mustBeNumeric}
        ymin (1,1) {mustBeNumeric}
        ymax (1,1) {mustBeNumeric}
        zmin (1,1) {mustBeNumeric}
        zmax (1,1) {mustBeNumeric}
    end
    methods
        function obj = roi_UserDefined(positions,amplitudes,dims)
            obj.positions = positions;
            obj.amplitudes = amplitudes;
            obj.dims = dims;
            obj.N = length(amplitudes);
            
            x = positions(:,1);
            y = positions(:,2);
            z = positions(:,3);
            obj.xmin = min(x);
            obj.xmax = max(x);
            obj.ymin = min(y);
            obj.ymax = max(y);
            obj.zmin = min(z);
            obj.zmax = max(z);
        end
        function [positions,amplitudes] = create(obj)
            positions = obj.positions;
            amplitudes = obj.amplitudes;
        end
    end
end