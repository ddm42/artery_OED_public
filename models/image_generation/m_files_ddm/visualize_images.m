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
%           zs - vector of z-positions for each z dimension
%           xs - vector of x-positions of each image line
% 
function visualize_images(imgs,DR,zs,xs,times,varargin)
    narginchk(5,7)
    switch nargin
        case 5
            delay = 0.5; % seconds
            title_str = '';
        case 6
            delay = varargin{1};
            title_str = '';
        case 7
            delay = varargin{1};
            title_str = varargin{2};
    end

    for j = 1:size(imgs,3)
        img = squeeze(imgs(:,:,j));
        img = abs(img);

        % Postprocessing
        % get envelope of image signals
        env_gray=abs(hilbert(img)); % Hilbert(xr) --> xr + HT(xr)j
        
%         % make logarithmic compression to a dynamic range
%         % with proper units on the axis
%         env_dB=20*log10(env); % logarithmic compression for dB. No reference...
%         % needed because it will be shifted and scaled for image.
%         env_dB=env_dB-max(max(env_dB)); % all values become negative here
%         env_dB=env_dB+DR; % then they only show the top DR dB as not black
%         env_gray=env_dB/DR*127; % scaling to the range of the colormap gray(128)
        
        imagesc(xs,zs,env_gray);
        title(sprintf('%s: time=%.2e',title_str,times(j)))
        xlabel('x-position along transducer (m)')
        ylabel('z-depth from transducer (m)')
        colorbar
        pause(delay);
    end
end