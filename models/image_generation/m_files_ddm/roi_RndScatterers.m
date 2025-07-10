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

classdef roi_RndScatterers < roi_ParentClass
    % creates N randomly located point scatterers, uniformly distributed in
    % the field of view (FoV). The amplitudes have Gaussian distribution
    % with standard dev (amp_std).
    properties
        N (1,1) {mustBePositive,mustBeInteger} = 100
        %dimensions of FoV
        xmin (1,1) {mustBeNumeric}
        xmax (1,1) {mustBeNumeric}
        ymin (1,1) {mustBeNumeric}
        ymax (1,1) {mustBeNumeric}
        zmin (1,1) {mustBeNumeric}
        zmax (1,1) {mustBeNumeric}
        % amplitudes Gaussian
        seed (1,1) {mustBeNonnegative,mustBeInteger} = 42
        amp_std (1,1) {mustBeNonnegative} = 1 %
        amp_mean (1,1) {mustBeNumeric} = 0
    end
    methods
        function obj = roi_RndScatterers(N,dims,amp_std,amp_mean,seed)
            obj.N = N;
            obj.dims = dims;
            obj.xmin = dims(1,1);
            obj.xmax = dims(1,2);
            obj.ymin = dims(2,1);
            obj.ymax = dims(2,2);
            obj.zmin = dims(3,1);
            obj.zmax = dims(3,2);
            obj.amp_std = amp_std;
            obj.amp_mean = amp_mean;
            obj.seed = seed;
        end
        function [positions,amplitudes] = create(obj)
            % Create a local random stream with your chosen seed and generator
            s = RandStream('mlfg6331_64', 'Seed', obj.seed);

            % Place weak scatterers within field of view
            x = rand(s,obj.N,1)*(obj.xmax-obj.xmin)+obj.xmin;
            y = rand(s,obj.N,1)*(obj.ymax-obj.ymin)+obj.ymin;
            z = rand(s,obj.N,1)*(obj.zmax-obj.zmin)+obj.zmin;
            positions = [x y z];
            % Generate the amplitudes with a Gaussian distribution
            amplitudes=obj.amp_std*randn(s,obj.N,1)+obj.amp_mean;
        end
    end
end