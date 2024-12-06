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
%   init_xs - vector of image_line_locs
%   init_zs - vector of image depths


function [cropped_imgs,xs_crp,zs_crp] = crop_images(imgs,rect,init_xs,init_zs)

    xmin = rect(1);xmax = rect(2);zmin = rect(3);zmax = rect(4);
    x_logic = init_xs >= xmin & init_xs <= xmax;
    z_logic = init_zs >= zmin & init_zs <= zmax;
    xs_crp = init_xs(x_logic);
    zs_crp = init_zs(z_logic);
    c_new = sum(x_logic);
    b_new = sum(z_logic);
    N_t = size(imgs,3);

    cropped_imgs = zeros(b_new,c_new,N_t);
    for i = 1:N_t
        img = squeeze(imgs(:,:,i));
        [cropped_imgs(:,:,i),~,~] = image_crop(img,rect,init_xs,init_zs);
    end
end
