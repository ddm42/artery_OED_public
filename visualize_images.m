function visualize_images(imgs,t,depths,image_line_locs)
    no_lines = size(imgs,3);
    env = zeros(1,no_lines);
    for j = 1:size(imgs,1)
        img = squeeze(imgs(j,:,:));

        % Postprocessing
        % Adjust the data in time and display it as
        % a gray scale image
        for i=1:no_lines
            rf_env=abs(hilbert([img(:,i)])); % Hilbert(xr) --> xr + HT(xr)j
            env(1:size(rf_env,1),i)=rf_env;
        end
        
        % make logarithmic compression to a 60 dB dynamic range
        % with proper units on the axis
        env_dB=20*log10(env); % logarithmic compression for dB. No reference...
        % needed because it will be shifted and scaled for image.
        env_dB=env_dB-max(max(env_dB)); % all values become negative here
        env_dB=env_dB+60; % then they only show the top 60 dB as not black
        env_gray=env_dB/60*127; % scaling to the range of the colormap gray(128)
        
        image(image_line_locs,depths,env_gray);
        title(sprintf('time=%.2e',t(j)))
        xlabel('x-position along transducer (m)')
        ylabel('z-depth from transducer (m)')
        pause(.5);
    end
end