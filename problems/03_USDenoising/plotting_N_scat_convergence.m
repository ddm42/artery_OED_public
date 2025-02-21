% Daniel Michael - ddm42
%
% Purpose: generate samples for US denoising project
clc; clear;

%% Variables
problem_filename = "plotting_N_scat_convergence";
k_downsample_desired = 3;
seed = 43;
    
%% Add Path
% Thinkpad
addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
data_folder = "G:\My Drive\1_Work-Duke-Research\Artery_Research\data\artery_OED\";

% % Macbook Air
% addpath(genpath("/Users/ddm42/gitRepos/artery_OED"))
% addpath("/Users/ddm42/gitRepos/FieldII/m_files/")
% data_folder = '/Users/ddm42/Library/CloudStorage/GoogleDrive-defensedaniel@gmail.com/My Drive/1_Work-Duke-Research/Artery_Research/data/artery_OED/';

% % iomechlab cluster
% addpath(genpath("/home/ddm42/artery_OED/"))
% addpath("/home/ddm42/FieldII/")
% data_folder = '/data/ddm42/artery_OED/';

% % Gross 20 Windows
% addpath(genpath("C:\Users\ddm42\gitRepos\artery_OED\"))
% addpath("C:\Users\ddm42\gitRepos\FieldII\")
% data_folder = 'U:\ddm42\artery_OED\';

%% Start Field II
field_init

first_bool=true;
N_scat_ls = [8,40,200,1000,5000];
for N_scat = N_scat_ls
    
    %% Define System Variables
    % Set field properties
    fs_F2 = 100e6; % Sampling frequency [Hz]
    c = 1540; % Speed of sound [m/s]
    set_field('fs',fs_F2) 
    set_field('c',c) 
    
    %% Define Transducers
    % Transducer properties
    param = getparam('L7-4p');
    kerf = param.kerf; % meters
    % z_focus = param.focus; % meters
    focus=[0 0 1000]; % Initial focal point [m] <--------- What is the maximum depth for xdc_linear_array?
    N_elements = param.Nelements; %<------------------------------------CHANGE?
    element_height = param.height; % meters
    width = param.width; % meters
    f0 = param.fc; % Transducer center frequency [Hz]
    % bandwidth_pct = param.bandwidth; % 6-dB fractional bandwidth (in %)
        % Currently unused.
    lambda=c/f0; % Wave length [m]
    no_sub_x = 1; % mathematical subdivisions per physical element
    no_sub_y = 5; % mathematical subdivisions per physical element
    
    % Generate aperture for emission
    emit_aperture = TransducerAperture(xdc_linear_array (N_elements, ...
        width, element_height, kerf, no_sub_x, no_sub_y, focus));
        % Automatically centered at x=0,y=0. And the array is flat (z=0).
    
    % Generate aperture for reception
    receive_aperture = TransducerAperture(xdc_linear_array (N_elements,...
        width, element_height, kerf, no_sub_x, no_sub_y, focus));
    
    % Set reception center frequency
    receive_aperture = receive_aperture.set_impulse_response(f0,fs_F2);
    % Set emission center functions
    emit_aperture = emit_aperture.set_excitation_and_impulse(f0,fs_F2);
    
    %% Define Region of Interest (random)
    % % calculate dz related variables
    % k_downsample_desired = 2; % check if this was the final k_downsample
    k_downsample_precalculated = max(1,floor(fs_F2/2/f0));
    dz_precalculated = (c/2/fs_F2)*k_downsample_precalculated;
    dz_desired = dz_precalculated/k_downsample_desired;
    
    N_pixels_z = 64;
    N_pixels_x = 64;
    Dz = N_pixels_z*dz_precalculated; % .003
    % Dx = N_pixels_x*receive_aperture.dx; % .0128
    Dx = (N_pixels_x-1)*dz_precalculated; % 
    
    % calculate additional depth (required for vm to be proper length)
    Zwin = 6; % make sure this is > max_displacement_pixels
    add_depth = (Zwin-1)*dz_precalculated;
    
    % define roi
    roi_dims = [-Dx/2,Dx/2;receive_aperture.yc_min,receive_aperture.yc_max;.025-Dz/2-add_depth/2,.025+Dz/2+add_depth/2]; % m
    % N_scat = 50;
    scat_std = 1;
    scat_mean = 0;
    roi = roi_RndScatterers(N_scat,roi_dims,scat_std,scat_mean,seed);
    
    %% Image Generation model
    % % define angles
    N_angles_temp = 5; 
    theta_min_temp=-20*pi/180;
    theta_max_temp=-theta_min_temp;
    angles = linspace(theta_min_temp,theta_max_temp,N_angles_temp);
    
    % define zs
    zs = roi_dims(3,1):dz_desired:roi_dims(3,2);
    
    % define xs
    % xs = linspace(receive_aperture.xc_min,receive_aperture.xc_max,receive_aperture.no_ele);
    % xs = -receive_aperture.no_ele/2:1:receive_aperture.no_ele/2;
    % xs = xs*receive_aperture.dx;
    % xs = xs(xs>=roi_dims(1,1) & xs<=roi_dims(1,2));
    xs = roi_dims(1,1):dz_precalculated:roi_dims(1,2);
    imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2);
    
    % define frame rate (slow-time)
    % fprf = 1000; % [Hz] : good estimate for frame rate fprf=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
    fprf = 1200; % causes dispersion curve domain to equal [0,600]Hz like Urban's paper
    Tprf = 1/fprf; % seconds
    
    % define time vector
    n_slowTimeSteps = 3; % number of B-mode image time steps
    time = [Tprf*(-1),Tprf*(n_slowTimeSteps-2),Tprf]; % time=[t_i,t_f,dt]
    ts = time(1):time(3):time(2);
    
    % create Field II model
    verbose=1;
    imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,ts,verbose);
    
    %% IQ demodulation
    fdemod = f0; % fdemod
    iqdemod_mdl = model_IQdemod(fdemod);
    
    %% Autocorrelation
    Twin = 2;
    % Zwin = 6; % make sure this is > max_displacement_pixels
    MedFiltFlag = 0;
    TemporalFilter = 0;
    SpatialMedianFilter = 0;
    atcr_mdl = model_Autocorrelation(c,fprf,Twin,Zwin,MedFiltFlag,TemporalFilter,SpatialMedianFilter);
    
    %% 2D FFT
    fft_mdl = model_FFT(.010,.0103);
    
    %% Dispersion Curve
    p = 4;
    dispersion_mdl = model_DispersionCurve(p);
    
    %% Mechanics Model - Samples of Waves
    % spatial waves
    ratio_w_Nyquist_frequency = 1/20;
    dz_temp = dz_precalculated; % should be 4.62e-5. The dz for the downsampled image
    dx_temp = xs(2)-xs(1);
    f_space_min = min(1/dx_temp,1/dz_temp); % samples/m
    k = (2*pi)*f_space_min/2*ratio_w_Nyquist_frequency; % rad/m
    
    % temporal waves
    w = fprf*(2*pi)/20; % rad/s
    phi = pi/4;
    varphi = 0;
    atcr_range_upper_bound = c*fprf/fdemod/8;
    u_amp = (1/2)*atcr_range_upper_bound*Tprf; % v_max*dt = v_max*Tprf
    
    % mechanics model
    dsp_fcn = dsp_PlaneWave(w,k,phi,u_amp,varphi);
    mechanics_mdl = model_dsp();
    mechanics_mdl.dsp_fcn = dsp_fcn;
    
    %% SuperModel
    submodels = {mechanics_mdl,imgen_mdl,iqdemod_mdl,atcr_mdl};%,fft_mdl,dispersion_mdl};
    experiment_mdl = model_SuperModel(submodels);
    data_in.dsp_fcn = dsp_fcn; 
    experiment_mdl = experiment_mdl.solve(data_in);
    data_out = experiment_mdl.data_out;
    
    %% unpack models
    submodels = experiment_mdl.submodels;
    mechanics_mdl = submodels{1};
    imgen_mdl = submodels{2};
    iqdemod_mdl = submodels{3};
    atcr_mdl = submodels{4};
    
    k_downsample = iqdemod_mdl.data_out.k_downsample;
    vm = data_out.vm;

    % store one line of the velocity estimate
    if first_bool == true
        vm_all = vm; % vm needs to be 2D (one timestep)
        first_bool = false;
    else
        vm_all(:,:,end+1) = vm;
    end
end

%% Save Data 
dateTimeString = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
var_filename = sprintf('%s_NscatConvergence_%s',problem_filename,dateTimeString);
save(fullfile(data_folder,problem_filename,var_filename))

%% Load Data
% var_filename = 'plotting_N_scat_convergence_20250217_141049.mat';
% load(strcat(data_folder,'\',problem_filename,'\',var_filename))

%% Plot theoretical velocities
figure(length(N_scat_ls)+1)
delay=0;
flip_sign_bool=1;
vm_t = mechanics_mdl.visualize_velocities(data_out.xs,data_out.zs,data_out.ts,delay,flip_sign_bool);
lims = clim;

%% Plot image line for each N_scat
% shift = 2;
% no_lines = size(vm_all,2);
% line_no = round(no_lines/2)+shift;
% 
% vm_line = squeeze(vm_all(:,line_no,:));
% s = [vm_line,vm_t(:,line_no)];
% s = normalize(s);
% err = vecnorm(s-s(:,end))/norm(s(:,end));
% err(end) = [];
% 
% % Figure
% N_scat_cell = arrayfun(@(x, y) sprintf('N_{scat}=%d,err=%.3e', x, y), N_scat_ls, err, 'UniformOutput', false);
% N_scat_cell{end+1} = 'theoretical';
% figure(28)
% for i=1:size(s,2)
%     plot(s(:,i)), hold on
% end
% hold off
% % title(sprintf('image-line=%.0f',line_no))
% % xlabel('depth [m]')
% ylabel('Normalized response')
% legend(N_scat_cell)
% ylim([-2 3.5])

%% Plot observed velocities
for i = 1:length(N_scat_ls)
    N_scat = N_scat_ls(i);
    atcr_mdl.data_out.vm = vm_all(:,:,i);
    vm = vm_all(:,:,i);

    figure(i)
    delay=0;
    atcr_mdl.visualize_velocities(data_out.zs, ...
        data_out.xs,data_out.ts,delay)
    
    % Calculate error
    vm_n = reshape(normalize(vm(:)),64,64);
    vm_t_n = reshape(normalize(vm_t(:)),64,64);
    rel_err_vm(i) = norm(vm_t_n-vm_n,"fro")/norm(vm_t_n,"fro"); % relative squared error?
    
    title(sprintf("estimated velocity. N_{scat}=%d. err=||v_n-v_t_n||_F/||v_t_n||_F=%.1f%%",N_scat,100*rel_err_vm(i)))
    clim([lims(1) lims(2)])
end

%% Plot difference in sequential Vs observed
rel_diff = zeros(length(N_scat_ls)-1,1);
N_scat_strs = cell(length(N_scat_ls)-1,1);
for i = 1:length(N_scat_ls)-1
    N_scat_1 = N_scat_ls(i);
    N_scat_2 = N_scat_ls(i+1);
    vm_1 = vm_all(:,:,i);
    vm_2 = vm_all(:,:,i+1);

    % Calculate diff
    vm_1 = reshape(normalize(vm_1(:)),64,64);
    vm_2 = reshape(normalize(vm_2(:)),64,64);
    rel_diff(i) = norm(vm_1-vm_2,"fro")/norm(vm_2,"fro");
    N_scat_strs{i} = sprintf("%.0f->%.0f",N_scat_1,N_scat_2);
end
N_scat_strs = string(N_scat_strs);

figure(29)
bar(rel_diff*100)
set(gca,'xticklabel',N_scat_strs)
title("Relative Difference as N_{scat} is increased")
ylabel("relative difference (%)")

%% Plot error as function of scatterers
figure(30)
bar(rel_err_vm*100)
set(gca,'xticklabel',string(N_scat_ls))
title("Relative Error vs N_{scat}")
ylabel("relative error (%)")

%% end program
xdc_free(receive_aperture.Th)
xdc_free(emit_aperture.Th)
field_end


