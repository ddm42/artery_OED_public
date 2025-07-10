% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
% 
classdef model_SuperModel < model_ParentClass
    % Super Model class to encapsulate submodels
    properties
        submodels % cell array of models
    end
    methods(Access=protected)
        function obj = doSolve(obj,data_in)
            obj.data_out = data_in;
            N = length(obj.submodels);
            for i = 1:N
                % Compute the submodels
                obj.submodels{i} = obj.submodels{i}.solve(obj.data_out);
                data_out = obj.submodels{i}.data_out;

                % Copy data output to SuperModel's data_out field
                fields = fieldnames(data_out); % Get the field names
                for j = 1:numel(fields)
                    fieldName = fields{j}; % Get the current field name
                    obj.data_out.(fieldName) = data_out.(fieldName); % Copy the data
                end
            end
        end
    end
    methods(Access=public)
        function obj = model_SuperModel(submodels)
            obj.submodels = submodels;
        end
        function [submodel_query, ids_query] = getSubmodel(obj, class_name, first_bool)
            arguments
                obj
                class_name {mustBeTextScalar}
                first_bool = 1
            end
        
            matches = cellfun(@(s) isa(s, class_name), obj.submodels);
            ids_query = find(matches);  % indices of matching submodels
        
            if isempty(ids_query)
                error("no submodels matched class_name")
            end
        
            if first_bool
                submodel_query = obj.submodels{ids_query(1)};
                ids_query = ids_query(1);
            else
                submodel_query = obj.submodels(ids_query);
            end
        end
    end
end






