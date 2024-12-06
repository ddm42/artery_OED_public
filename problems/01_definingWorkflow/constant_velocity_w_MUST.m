% Daniel Michael
%
% constant_velocity_example
% 
% Define workflow for full simulation using spherical wave example

% pseudocode
% % start program
% % define system variables
% % define region of interest - weak_scatterers
% % define displacements - wave
% % 
% % define transducers
% % choose and perform imaging technique
% % postprocessing? No
% % 
% % IQ demodulation
% % autocorrelation
% % end program

clc;clear;

%% Start Program
addpath(genpath("C:\Users\defen\gitRepos\artery_OED\"))
addpath("C:\Users\defen\gitRepos\FieldII\m_files\")
field_init
seed = 43;

%% Define System Variables
% Set field properties
fs_F2 = 100e6; % Sampling frequency [Hz]
c = 1540; % Speed of sound [m/s]
set_field('fs',fs_F2) 
set_field('c',c) 
dz = c/fs_F2/2; % divide by 2 for down-and-back

%% Define Transducers
% Transducer properties
param = getparam('L12-3v');
kerf = param.kerf; % meters
z_focus = param.focus; % meters <-------------------Not actually used later
N_elements = param.Nelements;
element_height = param.height; % meters
width = param.width; % meters
f0 = param.fc; % Transducer center frequency [Hz]
% bandwidth_pct = param.bandwidth; % 6-dB fractional bandwidth (in %)
    % Currently unused.
lambda=c/f0; % Wave length [m]
focus=[0 0 z_focus]; % Initial focal point [m]
no_sub_x = 1; % mathematical subdivisions per physical element
no_sub_y = 5; % mathematical subdivisions per physical element

% Generate aperture for emission
emit_aperture = TransducerAperture(xdc_linear_array (N_elements, ...
    width, element_height, kerf, no_sub_x, no_sub_y, focus));
    % Automatically centered at x=0,y=0. And the array is flat (z=0).

% Generate aperture for reception
receive_aperture = TransducerAperture(xdc_linear_array (N_elements,...
    width, element_height, kerf, no_sub_x, no_sub_y, focus));

% Set receive center frequency
receive_aperture.set_impulse_response(f0,fs_F2);
% Set emission center functions
emit_aperture.set_excitation_and_impulse(f0,fs_F2);
    % If I wanted to account for the bandwidth of the transducer, I would
    % added many sinusoids with frequencies within the specified bandwidth,
    % with a specific distribution for impulse response, rather than using
    % a single frequency response.

%% Define Region of Interest
roi_dims = [receive_aperture.xc_min,receive_aperture.xc_max;...
    receive_aperture.yc_min,receive_aperture.yc_max;...
    30/1000,40/1000]; % m
% scat_dens = 10; % scatterers/resolution-cell
% scat_N = scat_dens/dz/receive_aperture.dx*(roi_dims(1,1)-roi_dims(1,2))*(roi_dims(3,1)-roi_dims(3,2)); 
scat_N = 2000;
scat_std = 1;
scat_mean = 0;
roi = roi_RndScatterers(scat_N,roi_dims,scat_std,scat_mean,seed);
[positions,amplitudes] = roi.create();
% figure(2)
% scatter(positions(:,1),positions(:,3));
% set(gca, 'YDir', 'reverse')
% xlabel('x-position along transducer (m)')
% ylabel('z-depth from transducer (m)')

%% Displacement Class
% velocity = 2.16e-6/2; % m/s
velocity = .02; % m/s
dsp_obj = dsp_ConstantVelocity(velocity);

%% Generate Images
N_active=64; % number of active elements for each image line
focus_depth = (roi_dims(3,1)+roi_dims(3,2))/2;
img_Tq = imgTq_LinearArrayImaging(focus_depth,N_active,c,fs_F2);
% Tprf = 1/4; % seconds
% fprf = 1/Tprf; Hz
% z_shift = 1; % particle displacement between long time steps
% fprf = velocity/dz/6/z_shift; % Hz ---- dz_post_downsample=dz*k_downsample
% Tprf = 1/fprf; % slow-time period (seconds)
Tprf = 1e-3; % slow-time period (seconds)
fprf = 1/Tprf; % Hz ---- dz_post_downsample=dz*k_downsample

n_slowTimeSteps = 1; 
time = [0,Tprf*n_slowTimeSteps,Tprf]; % time=[t_i,t_f,dt]
times = time(1):time(3):time(2);
verbose = true;
[imgs,min_sample] = generate_images(img_Tq,emit_aperture,receive_aperture,roi,dsp_obj,times,fs_F2,verbose);

%% Crop Images
f_locs = img_Tq.get_focus_locations(emit_aperture);
image_line_locs = f_locs(:,1); % all image line locations
depths = ((0:1:((size(imgs,1)-1)))+min_sample)*dz;
crop_dims = [roi_dims(1,1) roi_dims(1,2) roi_dims(3,1) roi_dims(3,2)];
[imgs,image_line_locs,depths] = crop_images(imgs,crop_dims,image_line_locs,depths);

%% Visualize displacements
figure(1)
% dsp_obj.visualize(positions)
dsp_obj.visualize_time(positions,times)
% dsp_obj.visualize_video(positions,times)

%% IQ demodulation
fdemod = f0; % fdemod
ham_order = 50; % hamming window order (for LPfilter)
[IQ,k_downsample] = iq_demodulation(imgs,ham_order,fdemod,fs_F2);
% [IQ,k_downsample] = rf2iq(imgs,fs,fc);

%% Visualize Images
figure(2)
% depths = ((0:1:((size(imgs,2)-1)))+min_sample)*dz; % Acceptable because only first/last depths are used
DR = 60; % dynamic range (dB)
depths = downsample(depths,k_downsample);
visualize_images(IQ,DR,depths,image_line_locs,times)

%% Autocorrelation
% Every velocity
Twin = 1; % how many slow time pulses do you expect the same point to be 
% traveling at the same velocity? Twin<=1 is the number of points included in
% the "signal" along the slow time direction (ensemble length). Twin is also equivalent to
% the number of slow time dimensions being removed.
Zwin = 10;
MedFiltFlag = 0;
vm = Autocorrelation1DZhao(IQ,c,fprf,fdemod,Twin,Zwin,MedFiltFlag);

%% Postprocessing
vm = velocity_postprocessing(vm,0,1);

%% Plotting
% Plotting parameters
dx = emit_aperture.dx;
% x = emit_aperture.xc_min:dx:emit_aperture.xc_max;
x = image_line_locs;
% z = min_sample*dz:k_downsample*dz:(min_sample*dz+size(vm,1)*dz*k_downsample);
% z = ((0:k_downsample:((size(vm,1)-1)*k_downsample))+min_sample)*dz;
z = depths(1:size(vm,1));
% z = dz*((1:size(vm,1))+min_sample-1);

figure(3)
% Flow that travels away from the transducer is depicted as blue (negative)
% Directionality comes from how the autocorrelation function approximates
% velocity.
% https://radiopaedia.org/articles/color-flow-doppler-ultrasound?lang=us#:~:text=Flow%20that%20travels%20away%20from,each%20color%20denoting%20higher%20velocities.
imagesc(x,z,squeeze(vm(:,:,1)))
xlabel('x-position along transducer (m)')
ylabel('z-depth from transducer (m)')
title(sprintf("vel:true=%.2e;avg=%.2e;mdn=%.2e;k_{ds}=%.0f",velocity, ...
    mean(vm,"all"),median(vm,"all"),k_downsample))
% colormap dopplermap
% clim([-3e-3 3e-3])
clrbr = colorbar;
clrbr.Label.String = 'velocity (m/s)';

% figure(1)
% for i = 1:size(vm,3)
%     imagesc(x,z,squeeze(vm(:,:,i)));
%     xlabel('x-position along transducer (m)');
%     ylabel('z-depth from transducer (m)');
%     title(sprintf('time=%.3e',times(i)));
%     colormap dopplermap
%     clrbr = colorbar;
%     clrbr.Label.String = 'velocity (m/s)';
%     pause(.5)
% end


%% View Received Signals between time steps
no_lines = size(IQ,2);
line_no = round(no_lines/2);
% line_no = 20;
s = abs(IQ(:,line_no,:));
s=s/max(max(s));
figure(4)
for i=1:size(imgs,3)
    plot(z,s(1:size(z,2),i)+i), hold on
end
hold off
title(sprintf('image-line=%.0f',line_no))
xlabel('depth [m]')
ylabel('Normalized response')




%% end program
xdc_free(emit_aperture.Th)
xdc_free(receive_aperture.Th)
field_end
