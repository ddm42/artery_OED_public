% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
% 

classdef model_NUFFT < model_FFT
    % 
    % non-uniform FFT (NUFFT)
    %
    %   use subset of xs and ts to compute FFT. Choose output ks and fs.
    %   based on Matlab "nufftn" function
    %
    %   x_mask_lims = [xlim(1), xlim(2), xlim(3), xlim(4)]
    %   x_mask_vals = [1, 0, 1]
    %   data_in.xs  = [xlim(1) x x x xlim(2) x x x x xlim(3) x x x xlim(4)]
    %   mask        = [        1 1 1   ,     0 0 0 0    ,    1 1 1        ]
    %
    % model that performs FFT on the 3D velocity array returned by the
    % autocorrelation model.
    properties
        x_res_factor % increase spectrum resolution
        t_res_factor % increase spectrum resolution
        x_mask_lims % limits for mask
        x_mask_vals % values for mask (1-keep, 0-remove)
        t_mask_lims % limits for mask
        t_mask_vals % values for mask (1-keep, 0-remove)
    end
    methods
        function obj = model_NUFFT(z_min,z_max,QuadrantFilter,x_res_factor, ...
                t_res_factor,x_mask_lims,x_mask_vals,t_mask_lims,t_mask_vals)
            arguments
                z_min
                z_max
                QuadrantFilter
                x_res_factor
                t_res_factor
                x_mask_lims {mustBeVector} = [-Inf, Inf]
                x_mask_vals {mustBeVector} = 1
                t_mask_lims {mustBeVector} = [-Inf, Inf]
                t_mask_vals {mustBeVector} = 1
            end
            % call model_FFT constructor
            obj@model_FFT(z_min,z_max,QuadrantFilter)

            % input checking
            assert(length(x_mask_lims)==(length(x_mask_vals)+1))
            assert(length(t_mask_lims)==(length(t_mask_vals)+1))

            % initialize properties
            obj.x_res_factor = x_res_factor;
            obj.t_res_factor = t_res_factor;
            obj.x_mask_lims = x_mask_lims;
            obj.x_mask_vals = x_mask_vals;
            obj.t_mask_lims = t_mask_lims;
            obj.t_mask_vals = t_mask_vals;
        end
    end
    methods
        function [vm_kspace,k_ls,f_ls,fs_t,fs_x] = computeFFT2(obj,data_in)

            % Compute frequency lists
            assert(length(data_in.atcr_ts)>1);
            dt = data_in.atcr_ts(2)-data_in.atcr_ts(1);
            fs_t = 1/dt; % [samples/s]

            assert(length(data_in.atcr_xs)>1);
            dx = data_in.atcr_xs(2)-data_in.atcr_xs(1);
            fs_x = 1/dx; % [samples/m]
            
            [M,N] = size(obj.data_out.vm_spacetime);
            k_ls = linspace(-fs_x/2,fs_x/2,M*obj.x_res_factor)'; % Frequency vector analagous for x
            f_ls = linspace(-fs_t/2,fs_t/2,N*obj.t_res_factor)'; % Frequency vector analagous for t

            % Mask the input domain and get indices
            [xs_masked, x_indices] = obj.applyMaskWithIndices(data_in.atcr_xs, obj.x_mask_lims, obj.x_mask_vals);
            [ts_masked, t_indices] = obj.applyMaskWithIndices(data_in.atcr_ts, obj.t_mask_lims, obj.t_mask_vals);
            
            % Extract corresponding rows and columns from vm_spacetime
            vm_spacetime_masked = obj.data_out.vm_spacetime(x_indices, t_indices);

            % Perform 2D FFT
            vm_kspace = nufftn(vm_spacetime_masked,{reshape(xs_masked,[],1), ...
                reshape(ts_masked,[],1)},{k_ls,f_ls});
            vm_kspace = reshape(vm_kspace,length(k_ls),length(f_ls));
        end
        
        function [masked_coords, indices] = applyMaskWithIndices(obj, coords, mask_lims, mask_vals)
            % Apply masking to coordinate vector based on limits and values
            % 
            % coords: input coordinate vector (xs or ts)
            % mask_lims: boundary limits [lim1, lim2, lim3, lim4, ...]
            % mask_vals: mask values [val1, val2, val3, ...] (1=keep, 0=remove)
            %
            % Example: mask_lims = [-Inf, -0.006, 0.006, Inf]
            %          mask_vals = [1, 0, 1]
            %          Keeps regions x < -0.006 and x > 0.006, removes -0.006 <= x <= 0.006
            
            coords = reshape(coords,[],1);
            mask_vals = reshape(mask_vals,1,[]);
            mask_lims = reshape(mask_lims,1,[]);

            % Vectorized approach using interp1 for efficiency
            % Replace infinite values with finite bounds larger than coordinate limits
            coord_range = max(coords) - min(coords);
            coord_margin = coord_range * 0.1; % 10% margin beyond data range
            interp_points = mask_lims;
            interp_points(mask_lims == -Inf) = min(coords) - coord_margin;
            interp_points(mask_lims == Inf) = max(coords) + coord_margin;
            
            % Create step function values at boundaries
            % Each segment gets its mask value
            step_values = [mask_vals, mask_vals(end)]; % Extend last value
            
            % Use 'previous' interpolation to assign mask values
            mask = interp1(interp_points, step_values, coords, 'previous', 'extrap');
            
            % Handle boundary points: set to 1 if either adjacent segment is 1
            for i = 2:length(interp_points)-1  % Skip first/last (infinite bounds)
                boundary_point = interp_points(i);
                on_boundary = abs(coords - boundary_point) < eps(boundary_point);
                if any(on_boundary)
                    left_val = mask_vals(i-1);   % Left segment value
                    right_val = mask_vals(i);    % Right segment value
                    % Set boundary points to 1 if either side is 1
                    mask(on_boundary) = max(left_val, right_val);
                end
            end
            
            % Find indices where mask == 1
            indices = find(mask == 1);
            
            % Return masked coordinates and indices
            masked_coords = coords(indices);
        end
    end
end