% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
% 

classdef model_FFT < model_ParentClass
    % model that performs FFT on the 3D velocity array returned by the
    % autocorrelation model.
    properties
        z_min % minimum depth used for velocity calculation
        z_max % maximum depth used for velocity calculation
        x_pad_factor % zero padding factor used to increase spectrum resolution
        t_pad_factor % zero padding factor used to increase spectrum resolution
        QuadrantFilter = 0 % QuadrantFilter specifies which quadrant of the 
        % (frequency, wavenumber) spectrum to use:
        % 0 = sum all quadrants; 
        % cos(kx - ωt) appears in Q2 (+k, -ω) and Q4 (+k, -ω) for
        % rightward-traveling real waves
    end
    methods
        function obj = model_FFT(z_min,z_max,x_pad_factor,t_pad_factor)
            obj.z_min = z_min;
            obj.z_max = z_max;
            obj.x_pad_factor = x_pad_factor;
            obj.t_pad_factor = t_pad_factor;
        end
    end
    methods (Access=protected)
        function obj = doSolve(obj,data_in)
            assert(isfield(data_in,'vm')) % particle velocities from autocorrelation_model
            assert(isfield(data_in,'ts'))
            assert(isfield(data_in,'xs'))
            assert(isfield(data_in,'zs'))

            % Crop vm to range [z_min,z_max] and average along depth. Then
            % convert vm to space-time (convert 3D -> 2D)
            [min_idx, max_idx] = bounds(find((obj.z_min <= data_in.zs) & (obj.z_max >= data_in.zs)));
            obj.data_out.vm_spacetime = squeeze(mean(data_in.vm(min_idx:max_idx,:,:),1));

            % Perform 2D FFT
            assert(length(data_in.ts)>1);
            dt = data_in.ts(2)-data_in.ts(1);
            obj.data_out.fs_t = 1/dt; % [samples/s]

            assert(length(data_in.xs)>1);
            dx = data_in.xs(2)-data_in.xs(1);
            obj.data_out.fs_x = 1/dx; % [samples/m]

            % zero-padding
            [M,N] = size(obj.data_out.vm_spacetime);
            M_desired = obj.x_pad_factor*M;
            N_desired = obj.t_pad_factor*N;
            
            [vm_kspace,k_ls,f_ls] = easyFFT2(obj.data_out.vm_spacetime,obj.data_out.fs_x,obj.data_out.fs_t,M_desired,N_desired);
                % f_ls [cycles/s] ; k_ls [cycles/m]

            % saving unprocessed data (in case phase plot is required)
            obj.data_out.vm_kspace_up = vm_kspace;
            obj.data_out.k_ls_up = k_ls;
            obj.data_out.f_ls_up = f_ls;

            %% POSTPROCESSING
            % 1. Taking the magnitude of each complex value
            vm_kspace = abs(vm_kspace);

            % 2. averaging the positive and negative frequencies
            % because 2D FFT's are conjugate symmetric for real-valued functions,
            % but we don't care about the wave's traveling direction. We only
            % care about the magnitude of the shear wave speed. With
            % impulsive waves, they usually will be traveling at equal
            % speed in both directions, so this postprocessing step is
            % usually unnecessary. But it came up in a test case.
            
            % Find indices
            k_p = k_ls>=0;
            f_p = f_ls>=0;
            k_n = k_ls<=0;
            f_n = f_ls<=0;

            % Extract Quadrants
            vmQ1 = vm_kspace(k_p,f_p);
            vmQ2 = vm_kspace(k_p,f_n);
            vmQ3 = vm_kspace(k_n,f_n);
            vmQ4 = vm_kspace(k_n,f_p);

            % Flip along axis lines (lining up with Q1)
            vmQ2 = flip(vmQ2,2);
            vmQ3 = flip(vmQ3,1);
            vmQ3 = flip(vmQ3,2);
            vmQ4 = flip(vmQ4,1);

            % Make same size
            n_k = min(sum(k_p),sum(k_n));
            n_f = min(sum(f_p),sum(f_n));
            vmQ1 = vmQ1(1:n_k,1:n_f);
            vmQ2 = vmQ2(1:n_k,1:n_f);
            vmQ3 = vmQ3(1:n_k,1:n_f);
            vmQ4 = vmQ4(1:n_k,1:n_f);

            % Prepare frequency lists
            f_ls = f_ls(f_p);
            f_ls = f_ls(1:n_f);
            k_ls = k_ls(k_p);
            k_ls = k_ls(1:n_k);

            % Sum and Average
            vm_kspace = (vmQ1+vmQ2+vmQ3+vmQ4)/4;
            
            % data_out
            obj.data_out.k_ls = k_ls;
            obj.data_out.f_ls = f_ls;
            obj.data_out.vm_kspace = vm_kspace;
            obj.data_out.xs = data_in.xs;
            obj.data_out.ts = data_in.ts;

            % data out
            obj.data_out.xs = data_in.xs;
            obj.data_out.ts = data_in.ts;
            switch obj.QuadrantFilter
                case 0
                    % data_out
                    obj.data_out.k_ls = k_ls;
                    obj.data_out.f_ls = f_ls;
                    obj.data_out.vm_kspace = vm_kspace;
                case 1
                    % data_out
                    obj.data_out.k_ls = k_ls;
                    obj.data_out.f_ls = f_ls;
                    obj.data_out.vm_kspace = vmQ1;
                case 2
                    % data_out
                    obj.data_out.k_ls = k_ls;
                    obj.data_out.f_ls = -f_ls;
                    obj.data_out.vm_kspace = vmQ2;
                case 3
                    % data_out
                    obj.data_out.k_ls = -k_ls;
                    obj.data_out.f_ls = -f_ls;
                    obj.data_out.vm_kspace = vmQ3;
                case 4
                    % data_out
                    obj.data_out.k_ls = -k_ls;
                    obj.data_out.f_ls = f_ls;
                    obj.data_out.vm_kspace = vmQ4;
            end


        end
    end
    methods(Access=public)
        function visualize_spacetime(obj)
            vm_spacetime = obj.data_out.vm_spacetime;
            ts = obj.data_out.ts;
            xs = obj.data_out.xs;
                
            imagesc(ts,xs,vm_spacetime)
            title("Space vs. Time")
            xlabel('time (s)')
            ylabel('x-position along transducer (m)')
            clrbr = colorbar;
            clrbr.Label.String = 'velocity (m/s)';
        end
        function visualize_kspace(obj,up_bool)
            arguments
                obj
                up_bool = 0;
            end

            if up_bool
                f_ls = obj.data_out.f_ls_up;
                k_ls = obj.data_out.k_ls_up;
                vm_kspace = abs(obj.data_out.vm_kspace_up); % plotting magnitude
            else
                f_ls = obj.data_out.f_ls;
                k_ls = obj.data_out.k_ls;
                vm_kspace = obj.data_out.vm_kspace;
            end

            % Plot
            imagesc(f_ls,k_ls,vm_kspace)
            set(gca, 'YDir', 'normal');
            title("Velocity Spectrum")
            xlabel('frequency (cycles/s)')
            ylabel('wavenumber (cycles/m)')
            clrbr = colorbar;
            clrbr.Label.String = 'magnitude (m/s)';
            colormap('jet')
        end
    end
end