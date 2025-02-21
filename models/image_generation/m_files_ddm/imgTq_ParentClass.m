% imgTq_cls
%
% imaging technique class - defines a method for producing an image for
% each timestep in simulation
%
% defines a method "get_img"
%   input:  emit_aperture - TransducerAperture object
%           receive_aperture - TransducerAperture object
%           x - scatterer positions at time t
%           a - scatterer amplitudes
%   output: img - received signals (technically voltages) 
% 

classdef (Abstract) imgTq_ParentClass
    % parent class for an imaging technique. 
    % must define function "get_img"
    properties
        fs_F2 (1,1) {mustBePositive} = 1 % sampling frequency used in Field II simulations
        c (1,1) {mustBePositive} = 1
    end
    methods (Abstract)
        get_img(obj,emit_aperture,receive_aperture,positions,amplitudes,verbose,dsp_fcn,t0,initial_positions)
        get_xs(obj,emit_aperture)
    end
end