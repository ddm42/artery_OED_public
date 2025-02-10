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
        ham_order (1,1) {mustBeInteger,mustBePositive} = 10 % hamming window order (for LPfilter)
    end
    methods
        function obj = model_IQdemod(fdemod)
            obj.fdemod = fdemod; % fdemod
        end
        function obj = solve(obj,data_in)
            assert(isnumeric(data_in.RF))
            assert(isfield(data_in,'dz')) % pixel gap distance in z-direction of RF
            assert(isfield(data_in,'c')) % speed of sound [m/s]
            if isfield(data_in,'fc')
                obj.fdemod = data_in.fc;
            end

            fs_zRF = data_in.c/2/data_in.dz; % sampling frequency in z-direction of RF
            [obj.data_out.IQ,obj.data_out.k_downsample] = iq_demodulation(data_in.RF,obj.ham_order,obj.fdemod,fs_zRF);
            obj.data_out.zs = downsample(data_in.zs,obj.data_out.k_downsample);
            obj.data_out.dz = data_in.dz*obj.data_out.k_downsample;
            obj.data_out.fdemod=obj.fdemod;
        end

        function visualize_images(obj,xs,ts,varargin)
            narginchk(3,4)
            switch nargin
                case 3
                    delay = 0.5; 
                case 4
                    delay = varargin{1};
            end
            DR = 60;% dynamic range (dB)
            title_str = 'uncompressed B-mode';
            visualize_images(obj.data_out.IQ,DR,obj.data_out.zs,xs,ts,delay,title_str)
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
            zs = obj.data_out.zs;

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