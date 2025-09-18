% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
% 

classdef model_IQdemod < model_ParentClass
    % model that performs IQ demodulation.
    % Justification: this is a separate model because the IQ data output is 
    % desired for viewing ultrasound images (as seen by Mayo).
    properties
        fdemod (1,1) {mustBePositive} = 1 % demodulation frequency
        filt_order (1,1) {mustBeInteger,mustBePositive} = 10 % hamming window order (for LPfilter)
    end
    methods
        function obj = model_IQdemod(fdemod)
            obj.fdemod = fdemod; % fdemod
        end
    end
    methods (Access=protected)
        function obj = doSolve(obj,data_in)
            assert(isnumeric(data_in.RF))
            assert(isfield(data_in,'rf_dz')) % pixel gap distance in z-direction of RF
            assert(isfield(data_in,'rf_zs'))
            assert(isfield(data_in,'c')) % speed of sound [m/s]
            if isfield(data_in,'fc')
                obj.fdemod = data_in.fc;
            end
            assert(isfield(data_in,'rf_ts'))
            assert(isfield(data_in,'rf_xs'))
            obj.data_out.iq_ts = data_in.rf_ts;
            obj.data_out.iq_xs = data_in.rf_xs;

            fs_zRF = data_in.c/2/data_in.rf_dz; % sampling frequency in z-direction of RF
            [obj.data_out.IQ,obj.data_out.k_downsample] = iq_demodulation(data_in.RF,obj.filt_order,obj.fdemod,fs_zRF);
            obj.data_out.iq_zs = downsample(data_in.rf_zs,obj.data_out.k_downsample);
            obj.data_out.iq_dz = data_in.rf_dz*obj.data_out.k_downsample;
            obj.data_out.fdemod=obj.fdemod;
        end
    end
    methods (Access=public)
        function visualize_images(obj,delay,log_scale_bool)
            arguments
                obj
                delay = 0.5
                log_scale_bool = 1
            end
            DR = 60;% dynamic range (dB)

            xs = obj.data_out.iq_xs;
            ts = obj.data_out.iq_ts;
            zs = obj.data_out.iq_zs;
            imgs = obj.data_out.IQ;

            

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
                title(sprintf('%s: time=%.2e',title_str,ts(j)))
                xlabel('x-position along transducer (m)')
                ylabel('z-depth from transducer (m)')
                colorbar
                pause(delay);
            end
            
        end
        function visualize_signals_btwn_timesteps(obj,varargin)
            narginchk(1,2)
            switch nargin
                case 1
                    shift = 0;
                case 2
                    shift = varargin{1}; % shifting the line being visualized
                    mustBeInteger(shift);
            end

            IQ = obj.data_out.IQ;
            zs = obj.data_out.iq_zs;

            no_lines = size(IQ,2);
            line_no = round(no_lines/2)+shift;
            s = abs(IQ(:,line_no,:));
            s=s/max(max(s));

            for i=1:size(IQ,3)
                plot(zs,s(1:size(zs,2),i)+i), hold on
            end
            hold off
            title(sprintf('image-line=%.0f',line_no))
            xlabel('depth [m]')
            ylabel('Normalized response')
            
        end
    end
end