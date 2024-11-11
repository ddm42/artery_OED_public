% visualize_images.m
%
% visualize_images function - visualizes images from a set of RF data or IQ 
% data.
% - finds envelope of signals
% - log-compresses to the dynamic range
% - displays each image with pauses.
%   
%   input:  imgs - set of RF or IQ images (NOT ANALYTIC/have not taken the
%   envelope of the signal)
%               size(imgs) = [a b c]
%                   a = depth samples
%                   b = image lines.
%                   c = slow time steps
%           DR - dynamic range (dB)
%           depths - vector of z-positions for each z dimension
%           image_line_locs - vector of x-positions of each image line
% 
function visualize_images(imgs,DR,depths,image_line_locs,times)
    no_lines = size(imgs,2);
    env = zeros(1,no_lines);
    for j = 1:size(imgs,3)
        img = squeeze(imgs(:,:,j));
        img = abs(img);

        % Postprocessing
        % get envelope of image signals
        for i=1:no_lines
            rf_env=abs(hilbert([img(:,i)])); % Hilbert(xr) --> xr + HT(xr)j
            env(1:size(rf_env,1),i)=rf_env;
        end
        
        % make logarithmic compression to a dynamic range
        % with proper units on the axis
        env_dB=20*log10(env); % logarithmic compression for dB. No reference...
        % needed because it will be shifted and scaled for image.
        env_dB=env_dB-max(max(env_dB)); % all values become negative here
        env_dB=env_dB+DR; % then they only show the top DR dB as not black
        env_gray=env_dB/DR*127; % scaling to the range of the colormap gray(128)
        
        image(image_line_locs,depths,env_gray);
        title(sprintf('time=%.2e',times(j)))
        xlabel('x-position along transducer (m)')
        ylabel('z-depth from transducer (m)')
        pause(.5);
    end
end