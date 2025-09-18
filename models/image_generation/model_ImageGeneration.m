% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   input:  input - generic input argument (ideally receives one argument)
%   output: output - generic output argument (ideally returns one output)
% 

classdef model_ImageGeneration < model_ParentClass
    % model that generates images using field 2
    properties
        imgTq imgTq_ParentClass = imgTq_LinearArrayImaging(1,1,1,1)
        emit_aperture TransducerAperture = TransducerAperture()
        receive_aperture TransducerAperture = TransducerAperture()
        roi roi_ParentClass = roi_RndScatterers(1,[1,1;1,1;1,1],1,1,1)
        ts {isnumeric} % time vector for each slow time step
        
        verbose % output messages boolean
    end
    methods
        function obj = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,ts,verbose)
            obj.imgTq = imgTq;
            obj.emit_aperture = emit_aperture;
            obj.receive_aperture = receive_aperture;
            obj.roi = roi;
            obj.ts = ts; 
            obj.verbose = verbose;
        end
    end
    methods (Access=protected)
        function obj = doSolve(obj,data_in)
            assert(isa(data_in.dsp_fcn,'dsp_ParentClass'))
            dsp_fcn = data_in.dsp_fcn;
            if isfield(data_in,'verbose')
                obj.verbose = data_in.verbose;
            end
            
            % Generate Images
            [RF,~,obj.data_out.positions,obj.data_out.amplitudes,obj.data_out.rf_dz,init_xs,init_zs] = obj.generate_images(dsp_fcn);
            
            % Crop Images
            crop_dims = [obj.roi.dims(1,1) obj.roi.dims(1,2) obj.roi.dims(3,1) obj.roi.dims(3,2)];
            [obj.data_out.RF,obj.data_out.rf_xs,obj.data_out.rf_zs] = crop_images(RF,crop_dims,init_xs,init_zs);

            if isempty(obj.data_out.RF)
                error("RF is empty after cropping.")
            end
            obj.data_out.fc = obj.emit_aperture.fc; % center frequency
            obj.data_out.c = obj.imgTq.c;
            obj.data_out.rf_ts = obj.ts;
        end
    end
    methods (Access=public)
        function [imgs,min_sample,positions,amplitudes,dz,xs,zs] = generate_images(obj,disp)
            % generate_images function - helper function that accepts an imgTq, set of
            % times, initial RoI, and a displacement function, and outputs a set of
            % RF images at associated with the set of times.
            %   input:  disp - object that defines the displacement function
            %   output: imgs - images at given times
            %           min_sample
            %           positions - initial scatterer positions
            %           amplitudes
            %           dz - pixel spacing in the z-direction
            % 

            % get initial region of interest
            [positions,amplitudes] = obj.roi.create();
        
            % gather images over time
            N_t = size(obj.ts,2);
            T = zeros(N_t,1);
            imgs = zeros(1,1,N_t); % zeros(N_t,M,no_lines);
            if obj.verbose
                progressbar('images','image line')
                progressbar(0,0)
            end
            for i = 1:N_t
                u = disp.displace(positions,obj.ts(i));
                x = positions+u;
                
                [img,T_row,dz] = obj.imgTq.get_img(obj.emit_aperture,obj.receive_aperture,x,amplitudes,obj.verbose,disp,obj.ts(i),positions);
                imgs(1:size(img,1),1:size(img,2),i) = img;
                T(i,1:size(T_row,2)) = T_row; % one T matrix row
                if obj.verbose
                    progressbar(i/N_t,[])
                end
            end
            
            % shift images based on each image line's start time
            fs_zHz = obj.imgTq.c/2/dz; % sampling frequency in z-direction (but in samples/second)
            no_lines = size(imgs,2); % number of image lines
            min_sample=min(min(T))*fs_zHz; % first nonzero sample 
            dim2 = size(imgs,1);
            for j = 1:N_t
                for i=1:no_lines
                    img_line= [zeros(round(T(j,i)*fs_zHz-min_sample),1);imgs(:,i,j)];
                    imgs(1:dim2,i,j)=img_line(1:dim2);
                end
            end

            % compute final image xs and zs
            xs = obj.imgTq.get_xs(obj.emit_aperture); % pixel x-locations
            zs = ((0:1:((size(imgs,1)-1)))+min_sample)*dz; % pixel z-locations

        end

        function visualize_images(obj,delay,log_scale_bool,first_bool)
            arguments
                obj
                delay
                log_scale_bool = 1
                first_bool = 0
            end
            DR = 60;% dynamic range (dB)
            
            imgs = obj.data_out.RF;
            zs = obj.data_out.rf_zs;
            xs = obj.data_out.rf_xs;
            
            for j = 1:size(imgs,3)
                img = squeeze(imgs(:,:,j));
                img = abs(img);
        
                % Postprocessing
                if log_scale_bool
                    % get envelope of image signals
                    env=abs(hilbert(img)); % Hilbert(xr) --> xr + HT(xr)j
                
                    % make logarithmic compression to a dynamic range
                    % with proper units on the axis
                    env_dB=20*log10(env); % logarithmic compression for dB. No reference...
                    % needed because it will be shifted and scaled for image.
                    env_dB=env_dB-max(max(env_dB)); % all values become negative here
                    env_dB=env_dB+DR; % then they only show the top DR dB as not black
                    env_gray=env_dB/DR*127; % scaling to the range of the colormap gray(128)
                    title_str = 'compressed (log-scale) B-mode';
                else
                    % get envelope of image signals
                    env_gray=abs(hilbert(img)); % Hilbert(xr) --> xr + HT(xr)j
                    title_str = 'uncompressed B-mode';
                end
                
                imagesc(xs,zs,env_gray);
                title(sprintf('%s: time=%.2e',title_str,obj.ts(j)))
                xlabel('x-position along transducer (m)')
                ylabel('z-depth from transducer (m)')
                colorbar
                if first_bool
                    break
                end
                pause(delay);
            end
        end
    end
end