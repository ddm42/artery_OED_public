% Daniel Michael - ddm42
%
% Purpose: to begin the Toy Problem
clc; clear;

%% Variables
problem_filename = "ROM";
N_scat = 1000;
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

%% Define System Variables
% Set field properties
fs_F2 = 100e6; % Sampling frequency [Hz]
c = 1540; % Speed of sound [m/s]
set_field('fs',fs_F2) 
set_field('c',c)

%% Mechanics model
mechanics_mdl = model_dsp();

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
%% Visualizing phase shift in RF signal
% figure(49)
% plot(emit_aperture.impulse_response)
% title('impulse response')
% figure(50)
% plot(emit_aperture.excitation)
% title('excitation')
% figure(51)
% plot(conv(emit_aperture.impulse_response,emit_aperture.excitation))
% title('impulse response *_t excitation')

%% Define Region of Interest (one scatterer)
% place scatterer directly under an element
x_idx = floor((emit_aperture.no_ele+1)/2);
x_pos = emit_aperture.xs(x_idx);
depth = .025; %%% actual center pixel depth value
scat_pos = [x_pos 0 depth];
roi_dims = [-.01 .01;0 0;scat_pos(3)-.001 scat_pos(3)+.001];
roi = roi_UserDefined(scat_pos,1,roi_dims);

%% Image Generation model
% % define angles
N_angles_temp = 1; 
theta_min_temp=0*pi/180;
theta_max_temp=theta_min_temp;%-theta_min_temp;
angles = linspace(theta_min_temp,theta_max_temp,N_angles_temp);

% define zs
% k_downsample_desired = 2; % check if this was the final k_downsample
k_downsample_precalculated = max(1,floor(fs_F2/2/f0));
dz_precalculated = (c/2/fs_F2)*k_downsample_precalculated;
dz_desired = dz_precalculated/k_downsample_desired;
zs = roi_dims(3,1):dz_desired:roi_dims(3,2);

% define xs
% xs = linspace(receive_aperture.xc_min,receive_aperture.xc_max,receive_aperture.no_ele);
% xs = 0;
xs = linspace(receive_aperture.xc_min,receive_aperture.xc_max,receive_aperture.no_ele);
xs = xs(xs>=roi_dims(1,1) & xs<=roi_dims(1,2));
fprf = 16000; % [Hz] pulse repetition frequency
imgTq = imgTq_CoherentCompounding(angles,xs,zs,c,fs_F2,fprf);

% define frame rate (slow-time)
% f_t = 1000; % [Hz] : good estimate for frame rate f_t=Fmax/n_angles ; Fmax=1/Ttravel ; Ttravel=2Depth/c ; Depth=about1cm; typical artery=2.5mm(belowSkin)+5mm(diameter);
f_t = fprf/N_angles_temp; % blurring is now being simulated. No need for fake slow-time frequency
T_t = 1/f_t; % seconds

% define time vector
% f_ls_min_desired = 100; %Hz
% Totaltimeneeded = 1/f_ls_min_desired; % s
% n_slowTimeSteps = (Totaltimeneeded/T_t)+1; % max(ts_Mayo)=.0187 seconds 
n_slowTimeSteps = 0;
time = [0,T_t*n_slowTimeSteps,T_t]; % time=[t_i,t_f,dt]
ts = time(1):time(3):time(2);

% create Field II model
verbose=1;
imgen_mdl = model_ImageGeneration(imgTq,emit_aperture,receive_aperture,roi,ts,verbose);

%% Supermodel Solve
% define data_in
data_in.dsp_fcn = dsp_ConstantVelocity(0);
data_in.verbose = verbose;

% pack models and solve
submodels = {mechanics_mdl,imgen_mdl};
experiment_mdl = model_SuperModel(submodels);
experiment_mdl = experiment_mdl.solve(data_in);

% unpack models
submodels = experiment_mdl.submodels;
mechanics_mdl = submodels{1};
imgen_mdl = submodels{2};

data_out = experiment_mdl.data_out;
xs = data_out.xs;
zs = data_out.zs;
dx = xs(2)-xs(1);
dz = zs(2)-zs(1);

% Save RF1
RF1 = experiment_mdl.data_out.RF;

%% visualize RF signal
figure(47)
delay = .05; % seconds
log_scale_bool = 0;
imgen_mdl.visualize_images(delay,log_scale_bool)
hold on
plot(scat_pos(1),scat_pos(3),'or')
legend('scatterer position')
figure(48)
imagesc(RF1)
colorbar

%% ReSolve

% create meshgrid
x_trans = linspace(-10,10,21)*3; %%%%%%%%%%% MUST BE INTEGERS
z_trans = linspace(-10,10,21)*3;
mustBeInteger(x_trans)
mustBeInteger(z_trans)
xvec = scat_pos(1)+x_trans*dx;
zvec = scat_pos(3)+z_trans*dz;
[X,Z] = meshgrid(xvec,zvec);
Xflat = X(:);
Zflat = Z(:);

Npoints = length(Xflat);
rel_diff = zeros(length(z_trans),length(x_trans));
for i = 1:length(x_trans)
    for j = 1:length(z_trans)
        % move scatterer
        imgen_mdl.roi.positions = [xvec(i) scat_pos(2) zvec(j)];
%         imgen_mdl.roi.positions = [scat_pos(1)+dx*trans_pos(1) scat_pos(2) scat_pos(3)+dz*trans_pos(3)];
    
        % solve
        submodels = {mechanics_mdl,imgen_mdl};
        experiment_mdl = model_SuperModel(submodels);
        experiment_mdl = experiment_mdl.solve(data_in);
        RF2 = experiment_mdl.data_out.RF;
    
        % Calculate Relative Difference
        rel_diff(j,i) = calc_rel_diff(RF1,RF2,x_trans(i),z_trans(j));
    end
end
    
%% Relative Difference Plot
figure(49)
scatter(Xflat, Zflat, [], rel_diff(:), 'filled');
colormap jet;             % or choose your preferred colormap
clbr = colorbar;             % add colorbar
clbr.Label.String = 'relative error';
xlabel('X position');
ylabel('Z position');
title(sprintf("%d-element L7-4 Transducer",param.Nelements))
set(gca,'Ydir','reverse')


%%

% % move scatterer
% trans_pos = [7 0 0]; % translation vector
% imgen_mdl.roi.positions = [scat_pos(1)+dx*trans_pos(1) scat_pos(2) scat_pos(3)+dz*trans_pos(3)];
% 
% % solve
% submodels = {mechanics_mdl,imgen_mdl};
% experiment_mdl = model_SuperModel(submodels);
% experiment_mdl = experiment_mdl.solve(data_in);
% RF2 = experiment_mdl.data_out.RF;
% 
% % Calculate Relative Difference
% rel_diff = norm(RF2(1+trans_pos(3):end,1+trans_pos(1):end)-RF1(1:end-trans_pos(3), ...
%     1:end-trans_pos(1)),"fro")/norm(RF1(1:end-trans_pos(3),1:end-trans_pos(1)),"fro");











function rel_diff = calc_rel_diff(RF1,RF2,tx,tz)
    % RF1 and RF2 must be equal size, and we are using as much of the image
    % as possible when calculating (i.e. the image size is not standadized as 3x3 for example).
    [Nz,Nx]=size(RF1);
    if tx>=0
        xmin1=1;
        xmin2=1+tx;
        xmax2=Nx;
        xmax1=Nx-tx;
    else
        xmin2=1;
        xmin1=1-tx;
        xmax1=Nx;
        xmax2=Nx+tx;
    end

    if tz>=0
        zmin1=1;
        zmin2=1+tz;
        zmax2=Nz;
        zmax1=Nz-tz;
    else
        zmin2=1;
        zmin1=1-tz;
        zmax1=Nz;
        zmax2=Nz+tz;
    end

    RF1_crop = RF1(zmin1:zmax1,xmin1:xmax1);
    RF2_crop = RF2(zmin2:zmax2,xmin2:xmax2);

    rel_diff = norm(RF2_crop-RF1_crop,"fro")/norm(RF1_crop,"fro");
end










