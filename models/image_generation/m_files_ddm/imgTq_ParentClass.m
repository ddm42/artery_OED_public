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

        % Noise parameters
        noise_enabled {mustBeNumericOrLogical} = false % enable/disable noise
        noise_mode {mustBeText} = 'snr' % 'snr' for SNR-based noise, 'fixed_std' for fixed standard deviation
        noise_snr_db {mustBeNumeric} = inf % SNR in dB (inf = no noise)
        noise_std {mustBeNumeric} = 0.01 % Fixed noise standard deviation (used when noise_mode = 'fixed_std')
    end
    properties (GetAccess=public,SetAccess=protected)
        SeedInternal (1,1) = 1 % random seed for noise generation
        RStream (1,1) RandStream = RandStream('mlfg6331_64', 'Seed', 1);
    end
    properties (Dependent)
        noise_seed
    end
    methods (Abstract)
        get_img(obj,emit_aperture,receive_aperture,positions,amplitudes,verbose,dsp_fcn,t0,initial_positions)
        get_xs(obj,emit_aperture)
    end    
    methods
        function s = get.noise_seed(obj)
            s = obj.SeedInternal;
        end
        function obj = set.noise_seed(obj, s)
            % RESETS RANDSTREAM
            validateattributes(s,{'numeric'},{'scalar','integer','nonnegative','finite'});
            obj.RStream = RandStream('mlfg6331_64', 'Seed', s);
            obj.SeedInternal = s;
        end
        function S_noisy = addNoise(obj, S)
            % addNoise - Add white Gaussian noise to received RF signals
            % 
            % Inputs:
            %   S - received signal matrix [Nt x Nd] where Nt=time samples, Nd=elements
            %
            % Output:
            %   S_noisy - signal with added noise
            
            % Calculate noise power based on mode
            if strcmp(obj.noise_mode, 'snr')
                % SNR-based noise (original implementation)
                signal_power = mean(abs(S(:)).^2);
                snr_linear = 10^(obj.noise_snr_db/10);
                noise_power = signal_power / snr_linear;
            elseif strcmp(obj.noise_mode, 'fixed_std')
                % Fixed standard deviation noise
                noise_power = obj.noise_std^2;
            else
                error('Invalid noise_mode. Must be ''snr'' or ''fixed_std''');
            end
            
            % Generate complex white Gaussian noise
            noise = sqrt(noise_power/2) * randn(obj.RStream,size(S));
            
            % Add noise to signal
            S_noisy = S + noise;
        end
    end
end