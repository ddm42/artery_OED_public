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
    methods
        function obj = model_SuperModel(submodels)
            obj.submodels = submodels;
        end
        function obj = solve(obj,data_in)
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
        function submodel_query = getSubmodel(obj,class_name,first_bool)
            arguments
                obj
                class_name {mustBeTextScalar} % must be single piece of text
                first_bool = 1 % return first value only
            end
            submodel_query = obj.submodels(cellfun(@(s) isa(s, class_name), obj.submodels));
            if first_bool
                submodel_query = submodel_query{1};
            end
        end
    end
end






