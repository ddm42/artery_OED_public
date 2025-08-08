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

classdef imgTq_CoherentCompounding < imgTq_ParentClass
    % Generates an ultrasound image by performing coherent compound imaging.
    % 
    % This function assumes the transducer is a 1D transducer whose element
    % locations vary in the x-direction.
    properties
        angles {mustBeNumeric,mustBeVector} = [1,1] % radians (down is 0) (CCW+)
        zs {mustBeNumeric} % vector of pixel center z's
        xs {mustBeNumeric} % vector of pixel center x's
        fprf % pulse repetition frequency
    end
    properties (Dependent)
        N_angles
        theta_min
        theta_max
        Tprf % pulse repetition period
    end
    methods
        function N_angles = get.N_angles(obj)
            N_angles = length(obj.angles);
        end
        function theta_min = get.theta_min(obj)
            theta_min = min(obj.angles);
        end
        function theta_max = get.theta_max(obj)
            theta_max = max(obj.angles);
        end
        function Tprf = get.Tprf(obj)
            Tprf = 1/obj.fprf;
        end
        function obj = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2,fprf)
            % angles
            obj.angles = angles;

            % xs
            assert((isuniform(xs)|isscalar(xs)),'xs is not uniformly spaced.') % important because medianfiltering assumes uniformly spaced in both spatial directions.
            obj.xs = xs; % x-coordinates of the pixels in the generated image

            % zs
            assert((isuniform(zs)|isscalar(zs)),'zs is not uniformly spaced.')
            obj.zs = zs; % z-coordinates of the pixels in the generated image

            % imgTq_ParentClass properties
            obj.c = c;
            obj.fs_F2 = fs_F2; % sampling frequency used in Field II simulations

            % pulse repetition frequency
            obj.fprf = fprf;
        end

        function [I,times,dz] = get_img(obj,emit_aperture,receive_aperture,positions,amplitudes,verbose,dsp_fcn,t0,initial_positions)
            % Input argument testing
            arguments
                obj imgTq_CoherentCompounding
                emit_aperture TransducerAperture
                receive_aperture TransducerAperture
                positions {mustBeNumeric} % positions at this time step
                amplitudes {mustBeNumeric}
                verbose {mustBeNumericOrLogical}
                dsp_fcn dsp_ParentClass
                t0 {mustBeScalarOrEmpty} % time at this time step
                initial_positions {mustBeNumeric} % positions at the initial time step
            end
            
            % Clear previous focus for transducers
            xdc_focus(emit_aperture.Th,0,[0 0 1000]);
            xdc_focus(receive_aperture.Th,0,[0 0 1000]);

            % Calculate element locations
            ds = linspace(emit_aperture.xc_min,emit_aperture.xc_max,emit_aperture.no_ele)';

            % Create image meshgrid
            [X,Z] = meshgrid(obj.xs,obj.zs);

            % Prepare emit_aperture variables
            element_nums = (1:emit_aperture.no_ele)';
            N_math_ele = emit_aperture.no_math_ele;
            % Pre-allocate some storage
            I=zeros(1,length(obj.xs)); % final image

            % Set the apodization to ones
            xdc_apodization (emit_aperture.Th, 0, ones(1,emit_aperture.no_ele));
            xdc_apodization (receive_aperture.Th, 0, ones(1,receive_aperture.no_ele));
            % Set the receive aperture delays to 0
            ele_delay (receive_aperture.Th, (1:receive_aperture.no_ele)', ...
                zeros(receive_aperture.no_ele,receive_aperture.no_math_ele));

            % For each angle
            t = t0;
            for j=1:obj.N_angles
                % Find angle
                angle = obj.angles(j);
                % Calculate time delays
                delays = (ds).*sin(angle)/obj.c;
                [delay_min,idx_min] = min(delays);
                delays = delays - delay_min;
                delays = delays*ones(1,N_math_ele);
                % Get referenced side x0 for tau calculation
                x0 = ds(idx_min);
                % Set the time delays for this angle
                ele_delay (emit_aperture.Th, element_nums, delays);

                % Calculate the received signal
                [S, t_min]=calc_scat_multi(emit_aperture.Th, receive_aperture.Th,...
                    positions, amplitudes);
                
                % Add white Gaussian noise if enabled
                if obj.noise_enabled
                    S = obj.addNoise(S);
                end
                
                % apply "pulse-echo envelope peak intensity" depth compensation
                f_exc = emit_aperture.fc;
                f_tx = emit_aperture.fc;
                f_rx = receive_aperture.fc;
                tau_comp = (1/f_exc)+(1/f_tx)+(1/f_rx);
                t_min = t_min - tau_comp;
                % Compute time vector
                Ts = 1/obj.fs_F2; % sampling period [Hz]
                ts = t_min + (0:Ts:Ts*(size(S,1)-1)); % time vector corresponding to depths of the received signal

                % Map received signal to image pixels
                J = obj.signals_to_image(S,Z,X,angle,ts,ds,x0);

                % Sum images for each angle
                I = I + J;

                % Update progressbar
                if(verbose)
                    progressbar([],j/obj.N_angles);
                end

                % Update time
                t = t + obj.Tprf;

                % Update positions between pulses
                u = dsp_fcn.displace(initial_positions,t);
                positions = initial_positions + u;
            end

            % calculate first time for each image line
            % (necessary for generate images)
            dz = obj.zs(2)-obj.zs(1);
            fs_z = obj.c/2/dz; % [samples/second]
            z_min = min(obj.zs); % meters
            min_sample = z_min/dz; 
            min_time = min_sample/fs_z; % seconds
            times = min_time*ones(1,length(obj.xs)); % first time for each image line
        end

        function J = signals_to_image(obj,S,Z,X,alpha,ts,ds,x0)
            % function that maps received signals from calc_scat_multi to
            % the image locations.
            %
            % input:
            %       S - signal vector - [Nt,Nd]
            %       Z - z-coordinates of image from meshgrid - [Nz,Nx]
            %       X - x-coordinates of image from meshgrid - [Nz,Nx]
            %       alpha - plane wave angle used to generate signal
            %       ts - time vector (corresponds to depths of signal)
            %       ds - vector of transducer element locations
            %       x0 - transducer location with 0 time delay
            % Output:
            %       J - image from signal S - [Nz,Nx]
            % 
            % Some of these functions can be replaced by MUST Toolbox
            % functions. Specifically DAS
            %   - I cited equations from Perrot_2021
            %
            %
            Nd = length(ds);
            J = zeros(size(X));
            for i = 1:Nd
                % find delays for each pixel-element pair
                Tau = imgTq_CoherentCompounding.plane_wave_echo_time_delay(Z,X,ds(i),alpha,x0,obj.c); % [Nz,Nx]
                    % corresponds to Eq. 2 from Perrot_2021

                % convert delays to row indices of S
                M = imgTq_CoherentCompounding.find_time_index(Tau,ts); % [Nz,Nx]
                    % corresponds to interpolation section (near Eq.9) from Perrot_2021
                
                % find signal values for every pixel
                s = S(:,i);
                K = zeros(size(M)); % [Nz,Nx]
                validMask = M ~= -1;
                validIdx = M(validMask);
                K(validMask) = s(validIdx);
                    % corresponds to DAS matrix-product
    
                % sum over all transducer elements
                J = J + K; % [Nz,Nx]
            end
        end
    end
    
    methods (Static)
        % Static methods are associated with a class but with a specific
        % instance of that class. Call these functions by
        % "classname.staticMethodName(args,...)" syntax.
        function Tau = plane_wave_echo_time_delay(Z,X,d_tr,alpha,x0,c)
            % plane_wave_echo_time_delay function - helper function
            % that calculates the time delay from the echo of a plane-wave
            % associated with each image pixel in meshgrid (Z,X), 
            % plane-wave angle (alpha_j), and transducer element (d_i). 
            % 
            % The equation for the time delay is from Montaldo et al.
            % (DOI:10.1109/TUFFC.2009.1067)
            arguments
                Z {mustBeNumeric} % [distance] - meshgrid matrix of image point Z-locations
                X {mustBeNumeric} % [distance] - meshgrid matrix of image point X-locations
                d_tr (1,1) {mustBeNumeric} % [distance] - transducer element location x. 
                % Same reference frame as "coord"
                alpha (1,1) {mustBeNumeric} % [rad] - plane-wave angle 
                % (down is alpha=0) (CCW+)
                x0 (1,1) {mustBeNumeric} % x0 - transducer location with 0 time delay
                c (1,1) {mustBePositive} % [distance/time] - speed of sound
            end

            d2 = Z.^2+(X-d_tr).^2;
            mustBeReal(d2);
            mustBeNonnegative(d2);
            
            D1 = Z.*cos(alpha);
            mustBeNonnegative(D1);
            D2 = (X-x0).*sin(alpha);
            mustBeNonnegative(D2);
            D3 = sqrt(d2);
            total_distance = D1+D2+D3;
            Tau = total_distance./c; % 2D array [Nz,Nx]
        end
        function M = find_time_index(Tau,t)
            % find_time_index function - helper function that calculates the closest
            % time value in the time vector and returns the index.
            arguments
                Tau {mustBeNumeric} % times of interest (2D array [Nz,Nx])
                t {mustBeNumeric} % vector of time values to interpolate 
                % between. the index is associated with this vector.
            end
            a = (Tau-t(1))./(t(2)-t(1));
            M = floor(a)+1; % <-----------possible source of ERROR in image???
            M((M > length(t)) | (M <= 0)) = -1; % if outside signal's range of time, then the signal voltage was near 0 at that time? 
        end
    end

    methods
        function xs = get_xs(obj,~)
            % function that outputs the pixel x-coordinates
            % This method can't be static because of "generate_images.m".

            % must output as a column vector
            xs = reshape(obj.xs,[],1);
        end
    end
end