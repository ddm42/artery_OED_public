% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   input:  input - generic input argument (ideally receives one argument)
%   output: output - generic output argument (ideally returns one output)
% 

classdef (Abstract) model_Mechanics < model_ParentClass
    % mechanics model that creates a displacement function from some
    % inputs. This was written to be compatible with a MOOSE FEM model that
    % requires some inputs to run a simulation and outputs a displacement
    % function that can be interpolated. Packaging the input file, running
    % the MOOSE app, and the interface with interacting with the mesh would
    % all be included in a subclass of model_Mechanics. But right now, it
    % is just a stand-in that outputs one of the dsp_ParentClass objects,
    % which represent displacement functions.
    methods (Abstract)
        solve(obj,data_in)
        get_velocities(obj,positions,times)
    end
end