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

classdef imgTq_LinearArrayImaging < imgTq_ParentClass
    % Generates an ultrasound image by performing linear array imaging.
    % Uses the Hamming function for apodization and has defined focus depth 
    % (z_focus) and number of active elements (N_active) during each scan
    % line.
    % 
    % This function assumes the transducer is a 1D transducer whose element
    % locations vary in the x-direction.
    %
    % Apodization in the form of the hamming function is being applied on
    % the active elements for emission and receive
    properties
        z_focus (1,1) {mustBeNumeric} % focus depth (in meters)
        N_active (1,1) {mustBePositive,mustBeInteger} = 1 % number of active elements per A-line
    end
    methods
        function obj = imgTq_LinearArrayImaging(z_focus,N_active,c,fs_F2)
            obj.z_focus = z_focus;
            obj.N_active = N_active;
            obj.c = c;
            obj.fs_F2 = fs_F2; % sampling frequency used in Field II simulations
        end
        function [image_data,times,dz] = get_img(obj,emit_aperture,receive_aperture,positions,amplitudes,verbose,dsp_fcn,t0,initial_positions)
            dz = obj.c/2/obj.fs_F2;
            % Do linear array imaging
            assert(obj.N_active<=emit_aperture.no_ele,"\n more active elements than elements in transducer.\n")
            no_lines=emit_aperture.no_ele-obj.N_active+1; % Number of A-lines in image
            % Pre-allocate some storage
            image_data=zeros(1,no_lines);
            times = zeros(1,no_lines);
            f_locs = obj.get_focus_locations(emit_aperture);
            for i=1:no_lines
                % Set the focus for this direction
                xdc_center_focus (emit_aperture.Th, [f_locs(i,1) 0 0]);
                xdc_focus (emit_aperture.Th, 0, [f_locs(i,:)]);
                xdc_center_focus (receive_aperture.Th, [f_locs(i,1) 0 0]);
                xdc_focus (receive_aperture.Th, 0, [f_locs(i,:)]);
                % Set the active elements using the apodization
                apo=[zeros(1, i-1) hamming(obj.N_active)' zeros(1, ...
                    emit_aperture.no_ele-obj.N_active-i+1)];
                xdc_apodization (emit_aperture.Th, 0, apo);
                xdc_apodization (receive_aperture.Th, 0, apo);
                % Calculate the received response
                [v, t1]=calc_scat(emit_aperture.Th, receive_aperture.Th,...
                    positions, amplitudes);
                % apply "pulse-echo envelope peak intensity" depth compensation
                assert(t1>0,"time output from calc_scat is negative or NaN. scatterers likely traveled behind aperture.")
                f_exc = emit_aperture.fc;
                f_tx = emit_aperture.fc;
                f_rx = receive_aperture.fc;
                tau_comp = (1/f_exc)+(1/f_tx)+(1/f_rx);
                t1 = t1 - tau_comp;
                % Add white Gaussian noise if enabled
                if obj.noise_enabled
                    S = obj.addNoise(S);
                end
                % Store the result
                image_data(1:max(size(v)),i)=v;
                times(i) = t1; % first time for each image line
                if(verbose)
                    progressbar([],i/no_lines);
                end
            end
        end
        function xs = get_xs(obj,emit_aperture)
            xyz = get_focus_locations(obj,emit_aperture);
            xs = xyz(:,1);
        end
        function f_locs = get_focus_locations(obj,emit_aperture)
            % outputs focus locations based on emit_aperture
            assert(obj.N_active<=emit_aperture.no_ele,"\n more active elements than elements in transducer.\n")
            no_lines=emit_aperture.no_ele-obj.N_active+1; % Number of A-lines in image
            x = zeros(no_lines,1);
            for i = 1:no_lines
                x(i)=((obj.N_active-1)/2+i-1)*emit_aperture.dx+emit_aperture.xc_min;
            end
            f_locs = [x,zeros(no_lines,1),obj.z_focus*ones(no_lines,1)]; % [x,y,z]
        end
    end
end