% roi_class
%
% region of interest class - defines the object of interest in the field 
% of view in the ultrasound image based on B-mode image intensities
%
% implements the SCATGAN method from:
% Al Bahou et al., "SCATGAN for Reconstruction of Ultrasound Scatterers 
% Using Generative Adversarial Networks"
%
% defines a method "create"
%   input:  
%   output: positions - initial positions of scatterers [nx3]
%           amplitudes - amplitudes of each scatterer [nx1]
% 

classdef roi_BmodeScatterers < roi_ParentClass
    % Creates scatterers based on B-mode image intensity using the method
    % from SCATGAN paper. Image intensities control both the mean and 
    % standard deviation of scatterer amplitude distributions.
    properties
        % Number of scatterers (same as roi_RndScatterers)
        N (1,1) {mustBePositive,mustBeInteger} = 100
        
        % Field of view dimensions (same as roi_RndScatterers)
        xmin (1,1) {mustBeNumeric}
        xmax (1,1) {mustBeNumeric}
        ymin (1,1) {mustBeNumeric}
        ymax (1,1) {mustBeNumeric}
        zmin (1,1) {mustBeNumeric}
        zmax (1,1) {mustBeNumeric}
        
        % B-mode image and coordinates
        bmode_image {mustBeNumeric} % 2D B-mode image [Nz x Nx]
        xs {mustBeNumeric} % x-coordinates of image pixels [Nx x 1]
        zs {mustBeNumeric} % z-coordinates of image pixels [Nz x 1]
        
        % SCATGAN parameters
        sigma_min (1,1) {mustBeNonnegative} = 0.1 % minimum std deviation
        sigma_max (1,1) {mustBeNonnegative} = 0.4 % maximum std deviation
        seed (1,1) {mustBeNonnegative,mustBeInteger} = 42
    end
    
    methods
        function obj = roi_BmodeScatterers(N, dims, bmode_image, xs, zs, sigma_min, sigma_max, seed)
            % Constructor (similar to roi_RndScatterers but with B-mode image)
            % Inputs:
            %   N - number of scatterers
            %   dims - [3x2] matrix defining ROI bounds [x_min x_max; y_min y_max; z_min z_max]
            %   bmode_image - [Nz x Nx] B-mode image (will be normalized to [0,1])
            %   xs - [Nx x 1] x-coordinates of image pixels
            %   zs - [Nz x 1] z-coordinates of image pixels
            %   sigma_min - (optional) minimum std deviation, default 0.1
            %   sigma_max - (optional) maximum std deviation, default 0.4
            %   seed - (optional) random seed, default 42
            
            % Set basic properties like roi_RndScatterers
            obj.N = N;
            obj.dims = dims;
            obj.xmin = dims(1,1);
            obj.xmax = dims(1,2);
            obj.ymin = dims(2,1);
            obj.ymax = dims(2,2);
            obj.zmin = dims(3,1);
            obj.zmax = dims(3,2);
            
            % Set B-mode image properties
            obj.bmode_image = bmode_image;
            obj.xs = xs(:); % ensure column vector
            obj.zs = zs(:); % ensure column vector
            
            % Set optional parameters
            if nargin >= 6
                obj.sigma_min = sigma_min;
            end
            if nargin >= 7
                obj.sigma_max = sigma_max;
            end
            if nargin >= 8
                obj.seed = seed;
            end
            
            % Validate inputs
            assert(size(bmode_image, 1) == length(zs), 'B-mode image rows must match z-coordinates length');
            assert(size(bmode_image, 2) == length(xs), 'B-mode image columns must match x-coordinates length');
        end
        
        function [positions, amplitudes] = create(obj)
            % Create scatterers based on B-mode image intensity using SCATGAN method
            
            % Create random stream (same as roi_RndScatterers)
            s = RandStream('mlfg6331_64', 'Seed', obj.seed);
            
            % Generate uniformly distributed scatterer positions (same as roi_RndScatterers)
            x = rand(s, obj.N, 1) * (obj.xmax - obj.xmin) + obj.xmin;
            y = rand(s, obj.N, 1) * (obj.ymax - obj.ymin) + obj.ymin;
            z = rand(s, obj.N, 1) * (obj.zmax - obj.zmin) + obj.zmin;
            positions = [x y z];
            
            % Normalize B-mode image to [0,1]
            I_normalized = obj.normalize_image(obj.bmode_image);
            
            % Generate amplitudes based on image intensity using SCATGAN method
            amplitudes = obj.generate_amplitudes(positions, I_normalized, s);
        end
        
        function I_norm = normalize_image(obj, I)
            % Normalize image to [0,1] range
            I_min = min(I(:));
            I_max = max(I(:));
            if I_max > I_min
                I_norm = (I - I_min) / (I_max - I_min);
            else
                I_norm = zeros(size(I));
            end
        end
        
        function amplitudes = generate_amplitudes(obj, positions, I_normalized, s)
            % Generate scatterer amplitudes based on SCATGAN method (vectorized)
            % 
            % From paper:
            % μ(x) = I(x)
            % σ(x) = -|(σ_max - σ_min)/2 * (I(x) - 1/2)| + σ_max
            % amplitudes ~ N(μ(x), σ(x)²) clipped to [0,1]
            
            % Vectorized interpolation of image intensities for all scatterers
            I_vals = interp2(obj.xs, obj.zs, I_normalized, positions(:,1), positions(:,3), 'linear', 0);
            
            % Handle any NaN or out-of-bounds values
            I_vals(isnan(I_vals) | I_vals < 0) = 0;
            I_vals(I_vals > 1) = 1;
            
            % Vectorized calculation of mean and standard deviation
            mu = I_vals; % μ(x) = I(x) for all scatterers
            
            % σ(x) = -|(σ_max - σ_min)/2 * (I(x) - 1/2)| + σ_max for all scatterers
            sigma = -abs((obj.sigma_max - obj.sigma_min) / 2 * (I_vals - 0.5)) + obj.sigma_max;
            
            % Vectorized sampling from normal distributions
            random_vals = randn(s, length(I_vals), 1);
            amplitudes = sigma .* random_vals + mu;
            
            % Vectorized clipping to [0,1] range
            amplitudes = max(0, min(1, amplitudes));
        end
        
        
        function visualize_scatterer_distribution(obj, positions, amplitudes)
            % Visualize the generated scatterer distribution
            
            figure;
            
            % Plot 1: Original B-mode image
            subplot(2,3,1);
            imagesc(obj.xs*1000, obj.zs*1000, obj.bmode_image);
            colorbar;
            xlabel('Lateral Position (mm)');
            ylabel('Axial Position (mm)');
            title('Original B-mode Image');
            axis image;
            
            % Plot 2: Normalized B-mode image
            subplot(2,3,2);
            I_norm = obj.normalize_image(obj.bmode_image);
            imagesc(obj.xs*1000, obj.zs*1000, I_norm);
            colorbar;
            xlabel('Lateral Position (mm)');
            ylabel('Axial Position (mm)');
            title('Normalized B-mode Image');
            axis image;
            
            % Plot 3: Scatterer positions colored by amplitude
            subplot(2,3,3);
            scatter3(positions(:,1)*1000, positions(:,3)*1000, positions(:,2)*1000, 20, amplitudes, 'filled');
            colorbar;
            xlabel('X Position (mm)');
            ylabel('Z Position (mm)');
            zlabel('Y Position (mm)');
            title('Scatterer Distribution');
            view(0, 90); % top view
            
            % Plot 4: Amplitude histogram
            subplot(2,3,4);
            histogram(amplitudes, 50);
            xlabel('Scatterer Amplitude');
            ylabel('Count');
            title('Amplitude Distribution');
            grid on;
            
            % Plot 5: 2D projection of scatterers
            subplot(2,3,5);
            scatter(positions(:,1)*1000, positions(:,3)*1000, 20, amplitudes, 'filled');
            colorbar;
            xlabel('Lateral Position (mm)');
            ylabel('Axial Position (mm)');
            title('Scatterer Projection (X-Z)');
            axis image;
            
            % Plot 6: Mean amplitude vs image intensity (vectorized)
            subplot(2,3,6);
            
            % Get normalized image for intensity lookup
            I_norm = obj.normalize_image(obj.bmode_image);
            
            % Vectorized approach: get image intensities for all scatterer positions
            scatterer_intensities = interp2(obj.xs, obj.zs, I_norm, positions(:,1), positions(:,3), 'linear', 0);
            
            % Handle any NaN or out-of-bounds values
            scatterer_intensities(isnan(scatterer_intensities) | scatterer_intensities < 0) = 0;
            scatterer_intensities(scatterer_intensities > 1) = 1;
            
            % Create scatter plot of amplitude vs intensity for each scatterer
            scatter(scatterer_intensities, amplitudes, 20, 'filled', 'MarkerFaceAlpha', 0.6);
            
            % Add trend line
            hold on;
            intensity_bins = linspace(0, 1, 10);
            mean_amps_binned = zeros(size(intensity_bins));
            for i = 1:length(intensity_bins)-1
                mask = (scatterer_intensities >= intensity_bins(i)) & (scatterer_intensities < intensity_bins(i+1));
                if sum(mask) > 0
                    mean_amps_binned(i) = mean(amplitudes(mask));
                end
            end
            valid_bins = mean_amps_binned > 0;
            plot(intensity_bins(valid_bins), mean_amps_binned(valid_bins), 'r-', 'LineWidth', 2, 'DisplayName', 'Binned Mean');
            hold off;
            
            xlabel('Normalized Image Intensity');
            ylabel('Scatterer Amplitude');
            title('Amplitude vs Intensity Relationship');
            legend('Individual Scatterers', 'Binned Mean');
            grid on;
            
            sgtitle('SCATGAN-based Scatterer Generation');
        end
    end
end