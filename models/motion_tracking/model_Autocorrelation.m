% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   input:  input - generic input argument (ideally receives one argument)
%   output: output - generic output argument (ideally returns one output)
% 

classdef model_Autocorrelation < model_ParentClass
    % model that calculates particle velocities using autocorrelation
    % methods applied to IQ demodulated data.
    properties
        c
        Twin
        Zwin
        MedFiltFlag
        TemporalFilter
        SpatialMedianFilter
    end
    methods
        function obj = model_Autocorrelation(c,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter)
            obj.c = c; % speed of sound 
            obj.Twin = Twin; % slow-time window of constant velocity for autocorrelation
            obj.Zwin = Zwin; % Zwin = depth window of constant velocity
            obj.MedFiltFlag = MedFiltFlag; % 3x3 window median filter layer for each slow-time step
            obj.TemporalFilter = TemporalFilter;
            obj.SpatialMedianFilter = SpatialMedianFilter;
        end
    end
    methods (Access=protected)
        function obj = doSolve(obj,data_in)
            obj.data_out.fdemod = data_in.fdemod; % accounting for downsampling
            if isfield(data_in,'verbose')
                verbose = data_in.verbose;
            else
                verbose = 1;
            end
            assert(isfield(data_in,'iq_ts')) % slow time vector from IQ demodulation
            assert(isfield(data_in,'iq_xs')) % lateral position vector from IQ demodulation
            assert(isfield(data_in,'iq_zs')) % depth vector from IQ demodulation
            f_t = 1/(data_in.iq_ts(2)-data_in.iq_ts(1)); % Hz - slow-time sampling frequency

            obj.data_out.atcr_range_upper_bound = obj.c*f_t/obj.data_out.fdemod/8; % max possible velocity that can be calculated by this autocorrelation function
            if verbose
                fprintf("Warning: max speed that can be calculated is %.4e [m/s].\n",obj.data_out.atcr_range_upper_bound) % output for user
            end

%             % 1D Autocorrelator
            obj.data_out.vm = Autocorrelation1DZhao(data_in.IQ,obj.c,f_t,obj.data_out.fdemod,obj.Twin,obj.Zwin,obj.MedFiltFlag);
            % Update vectors with unique naming
            obj.data_out.atcr_zs = (data_in.iq_zs(1:end-obj.Zwin+1)+data_in.iq_zs(1+obj.Zwin-1:end))/2;
            obj.data_out.atcr_ts = (data_in.iq_ts(1:end-obj.Twin)+data_in.iq_ts(1+obj.Twin:end))/2;
            obj.data_out.atcr_xs = data_in.iq_xs; % lateral positions unchanged
            

            % 2D Autocorrelator
%             dz = data_in.iq_zs(2)-data_in.iq_zs(1);
%             f_zHz = obj.c/2/dz;
%             obj.data_out.vm = Autocorrelation2D_ddm(data_in.IQ,obj.c,f_t,obj.data_out.fdemod,f_zHz,obj.Twin,obj.Zwin,obj.MedFiltFlag);
%             % Update vectors
%             obj.data_out.atcr_zs = (data_in.iq_zs(1:end-obj.Zwin)+data_in.iq_zs(1+obj.Zwin:end))/2;
%             obj.data_out.atcr_ts = (data_in.iq_ts(1:end-obj.Twin)+data_in.iq_ts(1+obj.Twin:end))/2;
            

            % Postprocessing
            [NS,NL,Ne] = size(obj.data_out.vm);
            if obj.SpatialMedianFilter == 1 % depth and length of transducer
                for n1 = 1:Ne
                    obj.data_out.vm(:,:,n1) = medfilt2(obj.data_out.vm(:,:,n1),[3 3]);
                end
            end
            if obj.TemporalFilter == 1 % long time direction
                [bf,af] = butter(3,[50/(f_t/2) 950/(f_t/2)]);
                for n1 = 1:NS
                    for n2 = 1:NL
                        obj.data_out.vm(n1,n2,:) = filtfilt(bf,af,obj.data_out.vm(n1,n2,:));
                    end
                end
            end
        end
    end
    methods (Access=public)
        function visualize_velocities(obj,delay)
            arguments
                obj
                delay = 0.5
            end

            xs = obj.data_out.atcr_xs;
            ts = obj.data_out.atcr_ts;
            zs = obj.data_out.atcr_zs;
            vm = obj.data_out.vm;
            for j = 1:size(vm,3)
                vm_j = squeeze(vm(:,:,j));
                
                imagesc(xs,zs,vm_j)
                title(sprintf('estimated velocity: time=%.2e',ts(j)))
                xlabel('x-position along transducer (m)')
                ylabel('z-depth from transducer (m)')
                % colormap dopplermap
%                 clim([-3e-3 3e-3])  % misleading sometimes
                clrbr = colorbar;
                clrbr.Label.String = 'velocity (m/s)';
                pause(delay);
            end


        end
    end
end