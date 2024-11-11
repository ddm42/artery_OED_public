% crop_images.m
% 
% crop_images is written to crop a 3D array of imgs within rect (inclusive)
%
% input 
%   imgs - 3D array
%       size(imgs) = [a b c]
%           a = depth samples
%           b = image lines.
%           c = slow time steps
%   rect - [xmin xmax zmin zmax] 
%   xs - vector of image_line_locs
%   zs - vector of image depths


function [cropped_imgs,xs_crp,zs_crp] = crop_images(imgs,rect,xs,zs)

    xmin = rect(1);xmax = rect(2);zmin = rect(3);zmax = rect(4);
    x_logic = xs >= xmin & xs <= xmax;
    z_logic = zs >= zmin & zs <= zmax;
    xs_crp = xs(x_logic);
    zs_crp = zs(z_logic);
    c_new = sum(x_logic);
    b_new = sum(z_logic);
    N_t = size(imgs,3);

    cropped_imgs = zeros(b_new,c_new,N_t);
    for i = 1:N_t
        img = squeeze(imgs(:,:,i));
        [cropped_imgs(:,:,i),~,~] = image_crop(img,rect,xs,zs);
    end
end
