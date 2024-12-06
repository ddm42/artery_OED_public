% Initialize Field II
clear;clc;
field_init;

%% Define System Variables
% Set field properties
fs_F2 = 100e6; % Sampling frequency [Hz]
c = 1540; % Speed of sound [m/s]
set_field('fs',fs_F2) 
set_field('c',c) 

%% Define Transducers
% Transducer properties
param = getparam('L12-3v');
kerf = param.kerf; % meters
% z_focus = param.focus; % meters
focus=[0 0 1000]; % Initial focal point [m] <------------------------What is a good value? Max value?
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

% Define scatterer position
positions = [0 0 .025]; % [x, y, z, amplitude]
amplitudes = 100;

ds = (emit_aperture.xc_min:emit_aperture.dx:emit_aperture.xc_max)';

emit_aperture2 = emit_aperture.Th;
receive_aperture2 = receive_aperture.Th;

% Set plane wave emission at angle pi/16
angle = -pi/16;
delays = sin(angle) * ds / c; % Calculate delays for plane wave
% xdc_apodization(emit_aperture, 0, ones(1, N_elements)); % Uniform apodization
ele_delay(emit_aperture2, (1:N_elements)', delays*ones(1,5)); % Apply the delays

% Loop through focal depths
focus_points = [.025,.1,1000,1e10,1e15];
for i = 1:length(focus_points)
% % for i = 1:1
% %     figure(7)
    figure(i)
    focal_depth = focus_points(i); % Current focal depth
    focus_point = [0 0 focal_depth]; % Current focus point
    
    % Set focus for receive apertures
    xdc_focus(receive_aperture2, 0, focus_point);
%     xdc_focus(emit_aperture2, 0, focus_point);
%     ele_delay(receive_aperture2, (1:N_elements)', zeros(N_elements,5));
    
    % Calculate the scattered response
    [S, t_start] = calc_scat_multi(emit_aperture2, receive_aperture2, positions,amplitudes);
    
    % Plot received signal for each element
    t = t_start + (0:(size(S, 1)-1)) / fs_F2; % Time axis

    S=abs(hilbert(S));

    plot(S(:,1))
    hold on
    for j=2:size(S,2)
        plot(S(:,j))
    end
    hold off

%     imagesc(t, 1:n_elements, rf_data'); % Display as an image
    
    title(sprintf('Focal Depth: %.3f m', focal_depth));
% %     title(sprintf('Focal Depth: infinite m'));
%     xlabel('Time [s]');
%     ylabel('Element');
    
%     pause(1); % Pause for 1 second
end

% Cleanup
xdc_free(emit_aperture2);
xdc_free(receive_aperture2);
field_end;



% %% 
% c = 1540;
% N_elements=10;
% no_sub_y = 5;
% element_no=(1:N_elements)';
% height = 1;
% y=((0:(no_sub_y-1))-(no_sub_y-1)/2)/no_sub_y*height;
% zf=30/1000;
% basic_delay=(zf-sqrt(y.^2+zf.^2))/c;


% %% easyFFT Testing
% % fw = 250; % cycles/s
% % fk = 250; % cycles/m or 1/wavelength
% % w = 2*pi*fw; % rad/s
% % k = 2*pi*fk; % rad/m
% 
% fw = 100; % cycles/s
% w = 2*pi*fw; % rad/s
% slope = 2;
% c = 1/slope;
% k = w/c; % rad/m
% fk = k/2/pi % cycles/m or 1/wavelength
% 
% n_x = 200; % n_samples in meter
% n_t = 200; % n_samples in time
% y = zeros(n_x,n_t);
% 
% fs_t = 1000; % samples/sec
% fs_x = 1000; % samples/meter
% 
% for i=1:n_x
%     for j=1:n_t
%         y(i,j)=sin(k*abs(i-n_x/2)/fs_x+w*j/fs_t);
%     end
% end
% d = linspace(1-n_x/2,n_x/2,n_x) / fs_x;
% t = (1:n_t)/fs_t;
% 
% 
% [Y,k_ls,w_ls] = easyFFT2(y,fs_x,fs_t);
% Y = abs(Y);
% 
% figure(7)
% imagesc(t,d,y)
% xlabel('time (s)')
% ylabel('length (m)')
% clrbr = colorbar;
% clrbr.Label.String = 'magnitude (m/s)';
% 
% % figure(8)
% % imagesc(Y)
% 
% figure(8)
% vm_kspace = abs(Y);
% vm_kspace = flip(vm_kspace,1);
% k_ls = flip(k_ls,2);
% 
% % Extract upper quadrant;
% k_Q1 = k_ls>=0;
% w_Q1 = w_ls>=0;
% fnew = w_ls(1,w_Q1);
% knew = k_ls(1,k_Q1);
% vmnew = vm_kspace(k_Q1,w_Q1);
% 
% % Plot
% imagesc(fnew,knew,vmnew)
% % imagesc(f_ls,k_ls,vm_kspace)
% set(gca, 'YDir', 'normal');
% title("Velocity Spectrum")
% xlabel('frequency (cycles/s)')
% ylabel('wavenumber (cycles/m)')
% clrbr = colorbar;
% clrbr.Label.String = 'magnitude (m/s)';


% %% ConstantWaveSpeed
% dsp_fcn = dsp_ConstantWaveSpeed(1,[0 0 0],[1 2 3 4 5],1,0);
% 
% X = [0 0 0; 1 1 1; 2 2 2; 3 3 3];
% t = 1;
% 
% u = dsp_fcn.displace(X,t)
% 
% %%
% model = model_ConstantWaveSpeed([1 2 3 4 5],1,[0 0 0],0);
% 
% data_in.c = 1;
% 
% model = model.solve(data_in);
% data_out = model.data_out;
% dsp_fcn = data_out.dsp_fcn;
% 
% X = [0 0 0; 1 1 1; 2 2 2; 3 3 3];
% t = 1;
% 
% u = dsp_fcn.displace(X,t)