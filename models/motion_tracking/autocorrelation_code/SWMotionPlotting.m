% SWMotionPlotting - ddm42 - Daniel Michael
% 

clear all;close all;clc;warning off;

tic;

%% Loading data
data_dir = 'C://Users/defen/Dropbox/IQData_US_VelocityEstimation_Autocorrelation/';
% filename0 = ['151456'; 
%     '152256'; 
%     '152503'; 
%     '152631'; 
%     '153721'; 
%     '154021'; 
%     '154248'; 
%     '154413'; ];
filename0 = '151456';
% filename = [data_dir,'IQDataSW20240202T',num2str(filename0(nn1,:)),'_Results1.mat'];
filename = [data_dir,'IQDataSW20240202T',num2str(filename0),'_Results1.mat'];
load(filename)

%% Plotting
% figure(1)
% imagesc(x,z,squeeze(vm(:,:,1)))
% xlabel('x-position along transducer (m)')
% ylabel('z-depth from transducer (m)')
% c = colorbar;
% c.Label.String = 'velocity (m/s)';


% % figure(1)
% for i = 1:size(vm,3)
%     imagesc(x,z,squeeze(vm(:,:,i)))
%     c = colorbar;
%     c.Label.String = 'velocity';
%     pause(.2)
% end

%% Make gif
% % Define the filename for the GIF
% filename = 'velocity_animation.gif';
% 
% % Loop through each frame
% for i = 1:size(vm,3)
%     imagesc(x, z, squeeze(vm(:,:,i)));
%     c = colorbar;
%     c.Label.String = 'velocity';
%     drawnow;
%     frame = getframe(gcf);
%     im = frame2im(frame);
%     [imind, cm] = rgb2ind(im, 256);
%     if i == 1
%         imwrite(imind, cm, filename, 'gif', 'Loopcount', inf, 'DelayTime', 0.25);
%     else
%         imwrite(imind, cm, filename, 'gif', 'WriteMode', 'append', 'DelayTime', 0.25);
%     end
% end

%% Make video
% Define the filename and create a VideoWriter object
filename = 'velocity_animation.mp4';
v = VideoWriter(filename, 'MPEG-4');
v.FrameRate = 4; % Set the desired frame rate (frames per second)
open(v);

% Loop through each frame
for i = 1:size(vm,3)
    imagesc(x, z, squeeze(vm(:,:,i)));
    c = colorbar;
    c.Label.String = 'velocity';
    axis tight;
    drawnow;
    frame = getframe(gcf);
    writeVideo(v, frame);
end

% Close the VideoWriter object
close(v);


%% Make videos
data_dir = 'C://Users/defen/Dropbox/IQData_US_VelocityEstimation_Autocorrelation/';
filename0 = ['151456'; 
    '152256'; 
    '152503'; 
    '152631'; 
    '153721'; 
    '154021'; 
    '154248'; 
    '154413'; ];
for nn1 = 1:size(filename0,2)
    
    filename = [data_dir,'IQDataSW20240202T',num2str(filename0(nn1,:)),'_Results.mat'];
    load(filename)

    % Define the filename and create a VideoWriter object
    filename = strcat(filename(1:end-12),'_video.mp4');
    v = VideoWriter(filename, 'MPEG-4');
    v.FrameRate = 4; % Set the desired frame rate (frames per second)
    open(v);
    
    % Loop through each frame
    for i = 1:size(vm,3)
        imagesc(x, z, squeeze(vm(:,:,i)));
        c = colorbar;
        c.Label.String = 'velocity';
        axis tight;
        drawnow;
        frame = getframe(gcf);
        writeVideo(v, frame);
    end
    
    % Close the VideoWriter object
    close(v);
end

