% model_cls
%
% model class - defines solve function
%       can also store different types of data
%
% defines a method "solve"
%   data_in:  input - generic input argument (ideally receives one argument)
%   data_out: output - generic output argument (ideally returns one output)
% 

classdef model_FFT_xz < model_ParentClass
    % model that performs FFT on the 3D velocity array returned by the
    % autocorrelation model.
    properties
    end
    methods
        function obj = model_FFT_xz()
        end
    end
    methods (Access=protected)
        function obj = doSolve(obj,data_in)
            assert(isfield(data_in,'vm')) % particle velocities from autocorrelation_model
            assert(isfield(data_in,'atcr_ts')) % time vector from autocorrelation
            assert(isfield(data_in,'atcr_xs')) % lateral position vector from autocorrelation
            assert(isfield(data_in,'atcr_zs')) % depth vector from autocorrelation

            % Perform 2D FFT
            assert(length(data_in.atcr_zs)>1);
            dz = data_in.atcr_zs(2)-data_in.atcr_zs(1);
            obj.data_out.fs_z = 1/dz; % [samples/m]

            assert(length(data_in.atcr_xs)>1);
            dx = data_in.atcr_xs(2)-data_in.atcr_xs(1);
            obj.data_out.fs_x = 1/dx; % [samples/m]
            
            [Nz,Nx,Nt] = size(data_in.vm);
            vm_kspace = zeros(Nz,Nx,Nt);
            for i = 1:Nt
                [vm_kspace(:,:,i),kz_ls,kx_ls] = easyFFT2(data_in.vm(:,:,i),obj.data_out.fs_z,obj.data_out.fs_x); % k_ls [cycles/m]
            end

            % saving unprocessed data (in case phase plot is required)
            obj.data_out.vm_kspace_up = vm_kspace;
            obj.data_out.kz_ls_up = kz_ls;
            obj.data_out.kx_ls_up = kx_ls;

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
            kz_p = kz_ls>=0;
            kx_p = kx_ls>=0;
            kz_n = kz_ls<=0;
            kx_n = kx_ls<=0;

            % Extract Quadrants
            vmQ1 = vm_kspace(kz_p,kx_p,:);
            vmQ2 = vm_kspace(kz_p,kx_n,:);
            vmQ3 = vm_kspace(kz_n,kx_n,:);
            vmQ4 = vm_kspace(kz_n,kx_p,:);

            % Flip along axis lines (lining up with Q1)
            vmQ2 = flip(vmQ2,2);
            vmQ3 = flip(vmQ3,1);
            vmQ3 = flip(vmQ3,2);
            vmQ4 = flip(vmQ4,1);

            % Make same size
            n_kx = min(sum(kx_p),sum(kx_n));
            n_kz = min(sum(kz_p),sum(kz_n));
            vmQ1 = vmQ1(1:n_kz,1:n_kx,:);
            vmQ2 = vmQ2(1:n_kz,1:n_kx,:);
            vmQ3 = vmQ3(1:n_kz,1:n_kx,:);
            vmQ4 = vmQ4(1:n_kz,1:n_kx,:);

            % Prepare frequency lists
            kx_ls = kx_ls(kx_p);
            kx_ls = kx_ls(1:n_kx);
            kz_ls = kz_ls(kz_p);
            kz_ls = kz_ls(1:n_kz);

            % Sum and Average
            vm_kspace = (vmQ1+vmQ2+vmQ3+vmQ4)/4;
            
            % data_out with unique naming
            obj.data_out.fftxz_kx_ls = kx_ls;
            obj.data_out.fftxz_kz_ls = kz_ls;
            obj.data_out.fftxz_vm_kspace = vm_kspace;
            obj.data_out.fftxz_xs = data_in.atcr_xs;
            obj.data_out.fftxz_zs = data_in.atcr_zs;
            obj.data_out.fftxz_ts = data_in.atcr_ts;
        end
    end
    methods (Access=public)
        function visualize_kspace(obj)
            kx_ls = obj.data_out.fftxz_kx_ls;
            kz_ls = obj.data_out.fftxz_kz_ls;
            vm_kspace = obj.data_out.fftxz_vm_kspace(:,:,1); % only plotting first time step
            vm_kspace = flip(vm_kspace,1);
            kz_ls = flip(kz_ls,2);

            % Plot
            imagesc(kx_ls,kz_ls,vm_kspace)
            set(gca, 'YDir', 'normal');
            title("Velocity Spectrum")
            xlabel('wavenumber (cycles/m)')
            ylabel('wavenumber (cycles/m)')
            clrbr = colorbar;
            clrbr.Label.String = 'magnitude (m/s)';
        end
    end
end