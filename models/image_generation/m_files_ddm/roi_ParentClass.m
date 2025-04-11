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

classdef (Abstract) roi_ParentClass
    % parent class for a region of interest (RoI) that defines scatterer
    % initial locations and amplitudes
    properties
        %dimensions of FoV
        dims (3,2) {mustBeNumeric} % units depend on speed of sound 
        % (likely written in m/s, so distance in meters)
    end
    methods (Abstract)
        create(obj)
    end
end