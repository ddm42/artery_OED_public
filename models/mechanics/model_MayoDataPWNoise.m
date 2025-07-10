% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   input:  input - generic input argument (ideally receives one argument)
%   output: output - generic output argument (ideally returns one output)
% 

classdef model_MayoDataPWNoise < model_MayoData
    % mechanics model that outputs a dsp_fcn object (subclass of
    % dsp_ParentClass) that can displace scatterers based on Mayo Clinic 
    % simulated motion data. with additive Gaussian white noise.
    properties
        SNRdB % [dB] 0dB=1AR; 20dB=10AR; 40dB=100AR; AR=amplitude ratio
        seed % random seed
    end
    methods
        function obj = model_MayoDataPWNoise(xs,ts,SNRdB,seed)
            arguments
                xs % inherited property
                ts % inherited property
                SNRdB = 20
                seed = 41
            end
            % call dsp_MayoData constructor
            obj@model_MayoData(xs,ts)

            % assign SNR value
            obj.SNRdB = SNRdB;

            % assign seed
            obj.seed = seed;
        end
    end
    methods (Access=protected)
        function obj = doSolve(obj,data_in)
            assert(isfield(data_in,'V'))
            V = data_in.V;
            [Nx,Nt] = size(V);

            % create local random stream
            s = RandStream('mlfg6331_64', 'Seed', obj.seed);

            % calculate dts vector
            ts_temp = obj.ts;
            ts_temp(end+1) = 2*ts_temp(end)-ts_temp(end-1);
            dts = ts_temp(2:end)-ts_temp(1:end-1);
            dts = reshape(dts,1,[]);

            % compute displacement noise standard deviation (sigma_u)
            SNR = 10^(obj.SNRdB/20);
            assert(SNR~=0)
            amplitude_PWV = mean(abs(V),"all")/SNR;

            

            V = V + randn(s,size(V))*sigma_v;
            
            % integrate V(x,t) over time to find U(x,t)
            U = zeros(Nx,Nt+1);
            for i = 1:Nt
                U(:,i+1) = U(:,i) + V(:,i)*dts(i);
            end

            % output a displacement function
            obj.data_out.dsp_fcn = dsp_MayoData(obj.xs,ts_temp,U);
        end
    end
end