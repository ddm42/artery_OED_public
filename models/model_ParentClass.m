% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
% 

classdef (Abstract) model_ParentClass
    % parent class for all models. trying to define a common API, but there
    % is room for customization at every stage
    %
    % class properties
    %       domains (i.e. x,t)
    %       (struct) data 
    %       submodels (vector) (for umbrella model)
    properties
        data_out
    end
    methods
        function obj = model_ParentClass()
        end
    end
    methods (Sealed)
        function obj = solve(obj,data_in)
            obj.data_out = {};
            obj = obj.doSolve(data_in);
        end
    end
    methods (Abstract, Access=protected)
        obj = doSolve(obj,data_in)
    end
end