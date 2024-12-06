% Daniel Michael
%
% spherical_wave_example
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

%% Start Program
field_init

%% Define System Variables
% Set field properties
fs = 100e6; % Sampling frequency [Hz]
c = 1540; % Speed of sound [m/s]
set_field('fs',fs) 
set_field('c',c) 

%% Define Region of Interest
seed = 43;
scat_N = 100;
roi_dims = [-30,30;0,0;30,40]/1000; % m
scat_amp = 1;
roi = roi_RndScatterers(scat_N,roi_dims,scat_amp,0,seed);
[positions,amplitudes] = roi.create();
% figure(2)
% scatter(positions(:,1),positions(:,3));
% set(gca, 'YDir', 'reverse')
% xlabel('x-position along transducer (m)')
% ylabel('z-depth from transducer (m)')

%% Displacement Class
f_motion = 1; % 1/s
lambda_shear = 10/10000; % m
k_motion = 2*pi/lambda_shear/10; % rad/m   k=2*pi/wavelength
Xc = [0 0 35]/1000; % m
Xa = 2/1000; % lambda % m
dsp_obj = dsp_SphericalWave(f_motion,k_motion,Xc,Xa);

%% Define Transducers
% Transducer properties
f0=3e6; % Transducer center frequency [Hz]
lambda=c/f0; % Wave length [m]
width=lambda; % Width of element
element_height=5/1000; % Height of element [m]
kerf=width/20; % Kerf [m]
z_focus=35/1000; % meters
focus=[0 0 z_focus]/1000; % Fixed focal point [m]
N_elements=192; % Number of elements in the transducer

% Generate aperture for emission
emit_aperture = TransducerAperture(xdc_linear_array (N_elements, ...
    width, element_height, kerf, 1, 5, focus));
    % Automatically centered at x=0,y=0. And the array is flat (z=0).

% Generate aperture for reception
receive_aperture = TransducerAperture(xdc_linear_array (N_elements,...
    width, element_height, kerf, 1, 5, focus));

% Create impulse responses
impulse_response=sin(2*pi*f0*(0:1/fs:2/f0));
impulse_response=impulse_response.*...
    hanning(max(size(impulse_response)))';
% Set emission impulse response
xdc_impulse (emit_aperture.Th, impulse_response); 
% Set reception impulse response
xdc_impulse (receive_aperture.Th, impulse_response); 

% Create excitation function
excitation=sin(2*pi*f0*(0:1/fs:2/f0));
% Set emission excitation
xdc_excitation (emit_aperture.Th, excitation); 

%% Generate Images
N_active=64; % number of active elements for each image line
img_Tq = imgTq_LinearArrayImaging(z_focus,N_active);
% Tprf = 1/4; % seconds
% fprf = 1/Tprf; Hz
fprf = 40*f_motion; % Hz
Tprf = 1/fprf; % seconds
n_slowTimeSteps = 2; 
time = [0,Tprf*n_slowTimeSteps,Tprf]; % time=[t_i,t_f,dt]
times = time(1):time(3):time(2);
verbose = true;
[imgs,min_sample] = generate_images(img_Tq,emit_aperture,receive_aperture,roi,dsp_obj,times,fs,verbose);

%% Visualize displacements
figure(2)
% dsp_obj.visualize(positions)
dsp_obj.visualize_time(positions,times)
% dsp_obj.visualize_video(positions,times)

%% Visualize Images
figure(3)
f_locs = img_Tq.get_focus_locations(emit_aperture);
image_line_locs = f_locs(:,1); % all image line locations
dz = c/fs/2; % divide by 2 for down-and-back
depths = ((0:1:((size(imgs,2)-1)))+min_sample)*dz;
visualize_images(imgs,times,depths,image_line_locs)

%% IQ demodulation
fd = f0;
[IQ,k_downsample] = iq_demodulation(imgs,50,fd,fs);

%% Autocorrelation
% size(IQ) = [Ne,NS,NL] ---> [NS,NL,Ne]
IQ = permute(IQ,[2 3 1]);

% Every velocity
Twin = 1; % how many slow time pulses do you expect the same point to be 
% traveling at the same velocity? Twin<=1 is the number of points included in
% the "signal" along the slow time direction (ensemble length). Twin is also equivalent to
% the number of slow time dimensions being removed.
Zwin = 20;
MedFiltFlag = 0;
vm = Autocorrelation1DZhao(IQ,c,fprf,fd,Twin,Zwin,MedFiltFlag);
IQ = permute(IQ,[3 1 2]);

%% Postprocessing
TemporalFilter = 0;
SpatialMedianFilter = 1;

[NS,NL,Ne] = size(vm);
if SpatialMedianFilter == 1 % depth direction (and between pulses)
    for n1 = 1:Ne
        vm(:,:,n1) = medfilt2(vm(:,:,n1),[3 3]);
    end
end

if TemporalFilter == 1 % long time direction (velocity vs. time)
    [bf,af] = butter(3,[50/(fprf/2) 950/(fprf/2)]);
    for n1 = 1:NS
        for n2 = 1:NL
            vm(n1,n2,:) = filtfilt(bf,af,vm(n1,n2,:));
        end
    end
end

%% Plotting
% Plotting parameters
dx = emit_aperture.dx;
% x = emit_aperture.xc_min:dx:emit_aperture.xc_max;
x = image_line_locs;
% z = min_sample*dz:k_downsample*dz:(min_sample*dz+size(vm,1)*dz*k_downsample);
z = ((0:k_downsample:((size(vm,1)-1)*k_downsample))+min_sample)*dz;
% z = dz*((1:size(vm,1))+min_sample-1);

% figure(1)
% imagesc(x,z,squeeze(vm(:,:,1)))
% xlabel('x-position along transducer (m)')
% ylabel('z-depth from transducer (m)')
% clrbr = colorbar;
% clrbr.Label.String = 'velocity (m/s)';

figure(1)
for i = 1:size(vm,3)
    imagesc(x,z,squeeze(vm(:,:,i)));
    xlabel('x-position along transducer (m)');
    ylabel('z-depth from transducer (m)');
    title(sprintf('time=%.3e',times(i)));
    clrbr = colorbar;
    clrbr.Label.String = 'velocity (m/s)';
    pause(.5)
end


%% View Received Signals between time steps
no_lines = size(IQ,3);
line_no = round(no_lines/2);
s = abs(IQ(:,:,line_no));
s=s/max(max(s));
figure(4)
for i=1:size(imgs,1)
    plot(z,s(i,1:size(z,2))+i), hold on
end
hold off
title(sprintf('image-line=%.0f',line_no))
xlabel('depth [m]')
ylabel('Normalized response')




%% end program
xdc_free(emit_aperture.Th)
xdc_free(receive_aperture.Th)
field_end
