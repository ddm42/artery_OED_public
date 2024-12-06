% image_crop.m
% 
% image_crop is written to crop a US image within rectangle (inclusive).
%
% input 
%   img - matrix
%       size(imgs) = [b c]
%           b = depth samples
%           c = image lines.
%   rect - [xmin xmax zmin zmax] 
%   xs - vector of image_line_locs
%   zs - vector of image depths
%


function [cropped_img,xs_crp,zs_crp] = image_crop(img,rect,xs,zs)

    narginchk(4,4)
    assert(length(xs)==size(img,2),'length(xs)!=size(img,1)')
    assert(length(zs)==size(img,1),'length(zs)!=size(img,2)')

    xmin = rect(1);xmax = rect(2);zmin = rect(3);zmax = rect(4);
    x_logic = xs >= xmin & xs <= xmax;
    z_logic = zs >= zmin & zs <= zmax;
    xs_crp = xs(x_logic);
    zs_crp = zs(z_logic);
    cropped_img = img(z_logic, :);
    cropped_img = cropped_img(:, x_logic);

end