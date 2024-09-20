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
seed = 42;
scat_N = 10000;
roi_dims = [-15,15;0,0;20,50]/1000; % m
scat_amp = 1;
roi = roi_RndScatterers(scat_N,roi_dims,scat_amp,0,seed);
[positions,amplitudes] = roi.create();
figure(2)
scatter(positions(:,1),positions(:,3));

%% Displacement Class
f_motion = 1; % 1/s
lambda_shear = 10/1000; % m
k_motion = 2*pi/lambda_shear; % rad/m   k=2*pi/wavelength
Xc = [0 0 35]/1000; % m
Xa = 2/1000; % lambda % m
dsp_obj = dsp_SphericalWave(f_motion,k_motion,Xc,Xa);

%% Visualize displacement
% figure(2)
% dsp_obj.visualize(positions)

%% Define Transducers
% Transducer properties
f0=3e6; % Transducer center frequency [Hz]
lambda=c/f0; % Wave length [m]
width=lambda; % Width of element
element_height=5/1000; % Height of element [m]
kerf=width/20; % Kerf [m]
focus=[0 0 50]/1000; % Fixed focal point [m]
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
no_lines=N_elements;
z_focus=50/1000; % meters
N_active=64; % number of active elements for each image line
img_Tq = imgTq_LinearArrayImaging(z_focus,N_active);
% Tprf = 1/4; % seconds
% fprf = 1/Tprf; Hz
fprf = 10*f_motion; % Hz
Tprf = 1/fprf; % seconds
n_slowTimeSteps = 2; 
time = [0,Tprf*n_slowTimeSteps,Tprf]; % time=[t_i,t_f,dt]
verbose = true;
[imgs,min_sample] = generate_images(img_Tq,emit_aperture,receive_aperture,roi,dsp_obj,time,fs,verbose);

%% Visualize Images
figure(3)
visualize_images(imgs)

%% IQ demodulation
fd = f0;
[IQ,k_downsample] = iq_demodulation(imgs,50,fd,fs);

%% Autocorrelation
% size(IQ) = [Ne,NS,NL] ---> [NS,NL,Ne]
IQ = permute(IQ,[2 3 1]);

Twin = 2;
Zwin = 3;
MedFiltFlag = 1;
vm = Autocorrelation1DZhao(IQ,c,fprf,fd,Twin,Zwin,MedFiltFlag);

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

%% Plotting parameters
dx = emit_aperture.dx;
dz = c/fs/2; % divide by 2 for down-and-back
x = emit_aperture.xc_min:dx:emit_aperture.xc_max;
% z = min_sample*dz:k_downsample*dz:(min_sample*dz+size(vm,1)*dz*k_downsample);
z = ((0:k_downsample:((size(vm,1)-1)*k_downsample))+min_sample)*dz;
% z = dz*((1:size(vm,1))+min_sample-1);

%% Plotting
figure(1)
imagesc(x,z,squeeze(vm(:,:,1)))
xlabel('x-position along transducer (m)')
ylabel('z-depth from transducer (m)')
clrbr = colorbar;
clrbr.Label.String = 'velocity (m/s)';


% figure(1)
% for i = 1:size(vm,3)
%     imagesc(x,z,squeeze(vm(:,:,i)))
%     c = colorbar;
%     c.Label.String = 'velocity';
%     pause(.2)
% end




%% end program
field_end
