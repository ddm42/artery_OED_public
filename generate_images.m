% generate_images.m
%
% generate_images function - helper function that accepts an imgTq, set of
% times, initial RoI, and a displacement function, and outputs a set of
% images at associated with the set of times.
%   input:  imgTq - imgTq class
%           emit_aperture - TransducerAperture object
%           receive_aperture - TransducerAperture object
%           roi - roi_object that creates the initial positions and
%           amplitudes
%           disp - disp_object that defines the displacement function
%           time = [t_i,t_f,dt] used for making times vector
%           fs - sampling frequency used in Field-II
%           verbose - output printed for imgTq (T/F)
%   output: imgs - images at given times
% 
function [imgs,min_sample] = generate_images(imgTq,emit_aperture,receive_aperture,roi,disp,times,fs,verbose)
    % get initial region of interest
    [positions,amplitudes] = roi.create();
%     roi_dims = roi.dims;

%     %calculate number of samples in depth direction
%     z_depth = 
%     M = % number of samples in fast time (depth) direction

    % gather images over time
    N_t = size(times,2);
    T = zeros(N_t,1);
    imgs = zeros(N_t,1,1); % zeros(N_t,M,no_lines);
    if verbose
        progressbar('images','image line')
        progressbar(0,0)
    end
    for i = 1:N_t
        x = positions+disp.displace(positions,times(i));
        [img,T_row] = imgTq.get_img(emit_aperture,receive_aperture,x,amplitudes,verbose);
        imgs(i,1:size(img,1),1:size(img,2)) = img;
        T(i,1:size(T_row,2)) = T_row;
        if verbose
            progressbar(i/N_t,[])
        end
    end
    
    % shift images based on each image line's start time
    no_lines = size(imgs,3); % number of image lines
    min_sample=min(min(T))*fs; % first nonzero sample 
    dim2 = size(imgs,2);
    for j = 1:N_t
        for i=1:no_lines
            img_line= [zeros(1,round(T(j,i)*fs-min_sample),1),imgs(j,:,i)];
            imgs(j,1:dim2,i)=img_line(1:dim2);
        end
    end
end